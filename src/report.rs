//! Result aggregation, TSV table and self-contained HTML report.

use std::fmt::Write as _;

pub const CATS: [&str; 5] = [
    "unmapped",
    "one_hit_one_genome",
    "multiple_hits_one_genome",
    "one_hit_multiple_genomes",
    "multiple_hits_multiple_genomes",
];

pub struct Results {
    pub wells: Vec<String>,
    pub barcodes: Vec<String>,
    pub assigned: Vec<u64>,
    pub screened: Vec<u64>,
    pub genomes: Vec<String>,
    pub cat: Vec<Vec<[u64; 5]>>, // [well][genome][category]
    pub nohit: Vec<u64>,
}

impl Results {
    pub fn new(wells: Vec<String>, barcodes: Vec<String>, assigned: Vec<u64>, genomes: Vec<String>, read_well: &[u32], status: &[Vec<u8>]) -> Self {
        let nw = wells.len();
        let ng = genomes.len();
        let mut cat = vec![vec![[0u64; 5]; ng]; nw];
        let mut nohit = vec![0u64; nw];
        let mut screened = vec![0u64; nw];
        for (i, &w) in read_well.iter().enumerate() {
            let w = w as usize;
            screened[w] += 1;
            let hits = (0..ng).filter(|&g| status[g][i] > 0).count();
            if hits == 0 {
                nohit[w] += 1;
            }
            for g in 0..ng {
                let c = match (status[g][i], hits > 1) {
                    (0, _) => 0,
                    (1, false) => 1,
                    (_, false) => 2,
                    (1, true) => 3,
                    (_, true) => 4,
                };
                cat[w][g][c] += 1;
            }
        }
        Results { wells, barcodes, assigned, screened, genomes, cat, nohit }
    }

    pub fn tsv(&self) -> String {
        let mut s = String::from("Sample\tBarcode\tGenome\treads_assigned\treads_screened");
        for c in CATS {
            write!(s, "\t{c}").unwrap();
        }
        for c in CATS {
            write!(s, "\tpct_{c}").unwrap();
        }
        s.push_str("\thit_no_genomes\tpct_hit_no_genomes\n");
        for w in 0..self.wells.len() {
            let n = self.screened[w];
            let pct = |x: u64| if n == 0 { 0.0 } else { x as f64 * 100.0 / n as f64 };
            for (g, gn) in self.genomes.iter().enumerate() {
                write!(s, "{}\t{}\t{}\t{}\t{}", self.wells[w], self.barcodes[w], gn, self.assigned[w], n).unwrap();
                for v in self.cat[w][g] {
                    write!(s, "\t{v}").unwrap();
                }
                for v in self.cat[w][g] {
                    write!(s, "\t{:.2}", pct(v)).unwrap();
                }
                writeln!(s, "\t{}\t{:.2}", self.nohit[w], pct(self.nohit[w])).unwrap();
            }
        }
        s
    }
}

fn esc(s: &str) -> String {
    s.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;").replace('"', "&quot;")
}

/// Sequential blue ramp (light -> dark), interpolated.
const RAMP: [(u8, u8, u8); 7] = [
    (0xf4, 0xf8, 0xfd),
    (0xcc, 0xe3, 0xfd),
    (0x9d, 0xc8, 0xf7),
    (0x51, 0x9c, 0xed),
    (0x25, 0x7d, 0xe0),
    (0x1b, 0x64, 0xbe),
    (0x0e, 0x3d, 0x7e),
];

fn ramp(pct: f64) -> (String, bool) {
    // sqrt scale so low-level contamination (1-5 %) is visible
    let t = (pct / 100.0).clamp(0.0, 1.0).sqrt() * (RAMP.len() - 1) as f64;
    let i = (t.floor() as usize).min(RAMP.len() - 2);
    let f = t - i as f64;
    let (a, b) = (RAMP[i], RAMP[i + 1]);
    let l = |x: u8, y: u8| (x as f64 + (y as f64 - x as f64) * f).round() as u8;
    let c = (l(a.0, b.0), l(a.1, b.1), l(a.2, b.2));
    (format!("#{:02x}{:02x}{:02x}", c.0, c.1, c.2), t > 3.2)
}

const CAT_COLORS: [&str; 4] = ["#257de0", "#f47230", "#00b894", "#f2a600"];
const CAT_LABELS: [&str; 4] = [
    "One hit, one genome",
    "Multiple hits, one genome",
    "One hit, multiple genomes",
    "Multiple hits, multiple genomes",
];

pub fn html(r: &Results, summary: &[(String, String)], subset: usize) -> String {
    let ng = r.genomes.len();
    let mut h = String::new();
    h.push_str(r#"<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><title>fastq_screenwell report</title>
<style>
:root{color-scheme:light;--surface:#fff;--text:#191919;--text2:#666;--grid:#e6e6e6}
body{font:13px/1.4 system-ui,-apple-system,Segoe UI,sans-serif;color:var(--text);background:var(--surface);margin:24px;max-width:1400px}
h1{font-size:20px;margin:0 0 4px} h2{font-size:16px;margin:28px 0 6px} p.note{color:var(--text2);margin:2px 0 10px}
table.sum td{padding:1px 12px 1px 0;vertical-align:top} table.sum td:first-child{color:var(--text2)}
.legend{display:flex;gap:16px;flex-wrap:wrap;margin:6px 0 10px;color:var(--text2)}
.legend span::before{content:"";display:inline-block;width:10px;height:10px;border-radius:2px;margin-right:5px;background:var(--c);vertical-align:-1px}
table.hm{border-collapse:separate;border-spacing:2px;font-variant-numeric:tabular-nums}
table.hm th{font-weight:600;font-size:11px;padding:2px 4px;cursor:pointer;user-select:none;position:sticky;top:0;background:var(--surface);white-space:nowrap}
table.hm th.g{writing-mode:vertical-rl;transform:rotate(180deg);height:110px;text-align:left;vertical-align:bottom}
table.hm th:hover{color:#257de0}
table.hm td{font-size:11px;padding:1px 5px;white-space:nowrap}
table.hm td.v{text-align:right;min-width:34px;border-radius:2px}
table.hm td.n{text-align:right;color:var(--text2)}
table.hm tr.low td.w{color:#c4232c}
table.hm tbody tr:hover td.w{text-decoration:underline}
.scale{display:flex;align-items:center;gap:6px;color:var(--text2);font-size:11px}
.scale .bar{width:220px;height:10px;border-radius:2px;background:linear-gradient(90deg,"#);
    for (i, c) in RAMP.iter().enumerate() {
        write!(h, "{}#{:02x}{:02x}{:02x} {:.0}%", if i > 0 { "," } else { "" }, c.0, c.1, c.2, i as f64 / 6.0 * 100.0).unwrap();
    }
    h.push_str(")}\n</style></head><body>\n<h1>fastq_screenwell: per-well contamination screen</h1>\n");

    // --- run summary
    h.push_str("<table class=\"sum\">");
    for (k, v) in summary {
        write!(h, "<tr><td>{}</td><td>{}</td></tr>", esc(k), esc(v)).unwrap();
    }
    h.push_str("</table>\n");

    // --- pooled fastq_screen-style chart
    let mut pooled = vec![[0u64; 5]; ng];
    for w in 0..r.wells.len() {
        for g in 0..ng {
            for c in 0..5 {
                pooled[g][c] += r.cat[w][g][c];
            }
        }
    }
    let tot: u64 = r.screened.iter().sum();
    let tot_nohit: u64 = r.nohit.iter().sum();
    let pct = |x: u64, n: u64| if n == 0 { 0.0 } else { x as f64 * 100.0 / n as f64 };
    h.push_str("<h2>All wells pooled</h2><p class=\"note\">Percentage of screened reads per genome, as in fastq_screen. Hover a bar for values.</p><div class=\"legend\">");
    for i in 0..4 {
        write!(h, "<span style=\"--c:{}\">{}</span>", CAT_COLORS[i], CAT_LABELS[i]).unwrap();
    }
    h.push_str("</div>");
    let label_w = 150.0;
    let plot_w = 700.0;
    let row_h = 22.0;
    let height = (ng as f64 + 1.0) * row_h + 30.0;
    write!(h, "<svg width=\"{}\" height=\"{}\" role=\"img\" font-size=\"11\">", label_w + plot_w + 60.0, height).unwrap();
    for t in [0, 25, 50, 75, 100] {
        let x = label_w + plot_w * t as f64 / 100.0;
        write!(h, "<line x1=\"{x}\" x2=\"{x}\" y1=\"0\" y2=\"{}\" stroke=\"#e6e6e6\"/><text x=\"{x}\" y=\"{}\" text-anchor=\"middle\" fill=\"#666\">{t}%</text>", height - 22.0, height - 8.0).unwrap();
    }
    for g in 0..=ng {
        let y = g as f64 * row_h + 4.0;
        let name = if g < ng { r.genomes[g].clone() } else { "No hit".to_string() };
        write!(h, "<text x=\"{}\" y=\"{}\" text-anchor=\"end\" fill=\"#191919\">{}</text>", label_w - 8.0, y + 11.0, esc(&name)).unwrap();
        let segs: Vec<(f64, &str, String)> = if g < ng {
            (0..4).map(|c| (pct(pooled[g][c + 1], tot), CAT_COLORS[c], CAT_LABELS[c].to_string())).collect()
        } else {
            vec![(pct(tot_nohit, tot), "#8a8a8a", "Hit no genomes".to_string())]
        };
        let mut x = label_w;
        let mut sum = 0.0;
        for (p, col, lab) in &segs {
            let wpx = plot_w * p / 100.0;
            if wpx > 0.0 {
                let gap = if wpx > 3.0 { 2.0 } else { 0.0 };
                write!(h, "<rect x=\"{x:.1}\" y=\"{y}\" width=\"{:.1}\" height=\"{}\" rx=\"2\" fill=\"{col}\"><title>{}: {}: {:.2}%</title></rect>", (wpx - gap).max(0.5), row_h - 8.0, esc(&name), lab, p).unwrap();
            }
            x += wpx;
            sum += p;
        }
        write!(h, "<text x=\"{:.1}\" y=\"{}\" fill=\"#666\">{:.1}%</text>", x + 4.0, y + 11.0, sum).unwrap();
    }
    h.push_str("</svg>\n");

    // --- per-well heatmap table
    h.push_str("<h2>Per well</h2><p class=\"note\">Genome columns: % of screened reads that hit only that genome (one or multiple hits). <b>Multi-genome</b>: % hitting two or more genomes. <b>No hit</b>: % hitting none. Hover a cell for the full breakdown; click a header to sort.");
    write!(h, " Well names in red have fewer than {} screened reads.</p>", subset).unwrap();
    h.push_str("<div class=\"scale\">0%<div class=\"bar\"></div>100% (square-root scale)</div><br>");
    h.push_str("<table class=\"hm\" id=\"hm\"><thead><tr><th data-t=\"s\">Well</th><th data-t=\"n\">Assigned</th><th data-t=\"n\">Screened</th>");
    for g in &r.genomes {
        write!(h, "<th class=\"g\" data-t=\"n\">{}</th>", esc(g)).unwrap();
    }
    h.push_str("<th class=\"g\" data-t=\"n\">Multi-genome</th><th class=\"g\" data-t=\"n\">No hit</th></tr></thead><tbody>\n");
    for w in 0..r.wells.len() {
        let n = r.screened[w];
        let multi = {
            // reads hitting >= 2 genomes = reads with category 3/4 in any genome; count via complement
            let any_hit = n - r.nohit[w];
            let single: u64 = (0..ng).map(|g| r.cat[w][g][1] + r.cat[w][g][2]).sum();
            any_hit - single
        };
        write!(
            h,
            "<tr{}><td class=\"w\" title=\"{}\">{}</td><td class=\"n\">{}</td><td class=\"n\">{}</td>",
            if (n as usize) < subset { " class=\"low\"" } else { "" },
            esc(&r.barcodes[w]),
            esc(&r.wells[w]),
            r.assigned[w],
            n
        )
        .unwrap();
        let cell = |h: &mut String, p: f64, tip: String| {
            let (bg, dark) = ramp(p);
            write!(h, "<td class=\"v\" style=\"background:{bg};color:{}\" title=\"{}\">{:.1}</td>", if dark { "#fff" } else { "#191919" }, esc(&tip), p).unwrap();
        };
        for g in 0..ng {
            let c = r.cat[w][g];
            let p = pct(c[1] + c[2], n);
            let mut tip = format!("{} / {}\n", r.wells[w], r.genomes[g]);
            for i in 0..4 {
                write!(tip, "{}: {:.2}%\n", CAT_LABELS[i], pct(c[i + 1], n)).unwrap();
            }
            write!(tip, "Unmapped: {:.2}%", pct(c[0], n)).unwrap();
            cell(&mut h, p, tip);
        }
        cell(&mut h, pct(multi, n), format!("{}: {} reads hit 2+ genomes", r.wells[w], multi));
        cell(&mut h, pct(r.nohit[w], n), format!("{}: {} reads hit no genome", r.wells[w], r.nohit[w]));
        h.push_str("</tr>\n");
    }
    h.push_str("</tbody></table>\n");
    h.push_str(r#"<script>
document.querySelectorAll('#hm th').forEach((th,i)=>{let asc=false;th.onclick=()=>{asc=!asc;const tb=document.querySelector('#hm tbody');
const rows=[...tb.rows];const num=th.dataset.t==='n';rows.sort((a,b)=>{let x=a.cells[i].textContent,y=b.cells[i].textContent;
let r=num?(parseFloat(x)-parseFloat(y)):x.localeCompare(y,undefined,{numeric:true});return asc?r:-r});rows.forEach(r=>tb.appendChild(r));}});
</script></body></html>
"#);
    h
}
