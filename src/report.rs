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

/// Sequential teal ramp (white -> #01665e), interpolated.
const RAMP: [(u8, u8, u8); 7] = [
    (0xf7, 0xfb, 0xfa),
    (0xd5, 0xee, 0xea),
    (0xa8, 0xdc, 0xd3),
    (0x6f, 0xc1, 0xb4),
    (0x35, 0x97, 0x8f),
    (0x0d, 0x7d, 0x73),
    (0x01, 0x66, 0x5e),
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

const CAT_LABELS: [&str; 4] = [
    "One hit / one genome",
    "Multiple hits / one genome",
    "One hit / multiple genomes",
    "Multiple hits / multiple genomes",
];

/// String literal safe inside a <script> block.
fn js_str(s: &str) -> String {
    let mut o = String::with_capacity(s.len() + 2);
    o.push('"');
    for ch in s.chars() {
        match ch {
            '"' => o.push_str("\\\""),
            '\\' => o.push_str("\\\\"),
            '<' => o.push_str("\\u003c"),
            '>' => o.push_str("\\u003e"),
            '&' => o.push_str("\\u0026"),
            c if (c as u32) < 0x20 || c == '\u{2028}' || c == '\u{2029}' => write!(o, "\\u{:04x}", c as u32).unwrap(),
            c => o.push(c),
        }
    }
    o.push('"');
    o
}

pub fn html(r: &Results, summary: &[(String, String)], subset: usize) -> String {
    let ng = r.genomes.len();
    let mut h = String::new();
    h.push_str(r#"<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><title>fastq_screenwell report</title>
<style>
:root{color-scheme:light;--surface:#fff;--text:#191919;--text2:#666}
body{font:13px/1.4 system-ui,-apple-system,Segoe UI,sans-serif;color:var(--text);background:var(--surface);margin:24px;max-width:1400px}
h1{font-size:20px;margin:0 0 4px} h2{font-size:16px;margin:24px 0 6px} p.note{color:var(--text2);margin:2px 0 8px}
table.sum td{padding:1px 12px 1px 0;vertical-align:top} table.sum td:first-child{color:var(--text2)}
.legend{display:flex;gap:14px;flex-wrap:wrap;margin:4px 0 6px;color:var(--text2);font-size:12px}
.legend span::before{content:"";display:inline-block;width:10px;height:10px;margin-right:5px;background:var(--c);vertical-align:-1px}
.cols{display:grid;grid-template-columns:1fr 1fr;gap:32px;align-items:start}
.ps{display:flex;gap:16px;align-items:flex-start}
.ps ol{list-style:none;margin:0;padding:0}
.ps li{padding:1px 6px;cursor:pointer;white-space:nowrap}
#sample{position:sticky;top:10px}
.ps li:hover{background:#eef3f8} .ps li.sel{background:#0571b0;color:#fff} .ps li.low{color:#c4232c} .ps li.sel.low{color:#fff}
table.hm{border-collapse:separate;border-spacing:2px;font-variant-numeric:tabular-nums}
table.hm th{font-weight:600;font-size:11px;padding:2px 4px;white-space:nowrap}
table.hm th.g{writing-mode:vertical-rl;transform:rotate(180deg);height:110px;text-align:left;vertical-align:bottom}
table.hm td{font-size:11px;padding:1px 5px;white-space:nowrap}
table.hm td.v{text-align:right;min-width:34px;border-radius:2px}
table.hm td.n{text-align:right;color:var(--text2)}
table.hm tr.low td.w{color:#c4232c}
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

    // --- FastQ Screen-style charts (drawn by the script below)
    let legend = "<div class=\"legend\"><span style=\"--c:#92c5de\">One hit / one genome</span><span style=\"--c:#0571b0\">Multiple hits / one genome</span><span style=\"--c:#f4a582\">One hit / multiple genomes</span><span style=\"--c:#ca0020\">Multiple hits / multiple genomes</span><span style=\"--c:#999999\">No hits</span></div>";
    write!(h, "<div class=\"cols\"><div><h2>All wells pooled</h2>{legend}<div id=\"pooled\"></div>\n").unwrap();
    write!(h, "<h2>Per sample</h2><p class=\"note\">Click a sample to show its chart. Samples in red have fewer than {} screened reads.</p>", subset).unwrap();
    h.push_str("<div class=\"ps\"><ol id=\"slist\">");
    for w in 0..r.wells.len() {
        write!(h, "<li data-i=\"{w}\"{} title=\"{}\">{}</li>", if (r.screened[w] as usize) < subset { " class=\"low\"" } else { "" }, esc(&r.barcodes[w]), esc(&r.wells[w])).unwrap();
    }
    h.push_str("</ol><div id=\"sample\"></div></div></div>\n<div>");

    // --- per-well heatmap table (samples-sheet order, not sortable)
    h.push_str("<h2>Per barcode</h2>");
    h.push_str("<div class=\"scale\">0%<div class=\"bar\"></div>100% (square-root scale)</div><br>");
    h.push_str("<table class=\"hm\"><thead><tr><th>Well</th><th>Assigned</th><th>Screened</th>");
    for g in &r.genomes {
        write!(h, "<th class=\"g\">{}</th>", esc(g)).unwrap();
    }
    h.push_str("<th class=\"g\">Multi-genome</th><th class=\"g\">No hit</th></tr></thead><tbody>\n");
    let pct = |x: u64, n: u64| if n == 0 { 0.0 } else { x as f64 * 100.0 / n as f64 };
    for w in 0..r.wells.len() {
        let n = r.screened[w];
        let multi = {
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
    h.push_str("</tbody></table></div></div>\n");

    // --- data for the charts
    h.push_str("<script>\nconst G=[");
    for (g, name) in r.genomes.iter().enumerate() {
        write!(h, "{}{}", if g > 0 { "," } else { "" }, js_str(name)).unwrap();
    }
    h.push_str("];\nconst W=[\n");
    for w in 0..r.wells.len() {
        write!(h, "{{n:{},b:{},a:{},s:{},h:{},c:[", js_str(&r.wells[w]), js_str(&r.barcodes[w]), r.assigned[w], r.screened[w], r.nohit[w]).unwrap();
        for g in 0..ng {
            let c = r.cat[w][g];
            write!(h, "{}[{},{},{},{}]", if g > 0 { "," } else { "" }, c[1], c[2], c[3], c[4]).unwrap();
        }
        h.push_str("]},\n");
    }
    h.push_str(r##"];
const COL=['#92c5de','#0571b0','#f4a582','#ca0020','#999999'];
const LAB=['One hit / one genome','Multiple hits / one genome','One hit / multiple genomes','Multiple hits / multiple genomes','No hits'];
function esc(s){return String(s).replace(/&/g,'&amp;').replace(/</g,'&lt;').replace(/>/g,'&gt;').replace(/"/g,'&quot;')}
// FastQ Screen bar chart: one stacked bar per genome + "No hits", y = % mapped (0-100)
function chart(title,s,c,h){
  const bw=18,gap=12,left=46,top=8,ph=150,bot=64;
  const nb=G.length+1,wd=left+nb*(bw+gap)+gap,ht=top+ph+bot;
  const y=v=>top+ph-ph*v/100,p=x=>s?x*100/s:0;
  let o=`<div style="font-weight:600;margin:0 0 2px">${esc(title)}</div><svg width="${wd}" height="${ht}" font-size="11" role="img">`;
  for(const t of [0,20,40,60,80,100]){o+=`<line x1="${left}" x2="${wd-gap/2}" y1="${y(t)}" y2="${y(t)}" stroke="#e6e6e6"/><text x="${left-6}" y="${y(t)+4}" text-anchor="end" fill="#666">${t}</text>`}
  o+=`<text transform="translate(12,${top+ph/2}) rotate(-90)" text-anchor="middle" fill="#666">% Mapped</text>`;
  for(let i=0;i<nb;i++){
    const x=left+gap+i*(bw+gap),name=i<G.length?G[i]:'No hits';
    const segs=i<G.length?c[i].map((v,k)=>[p(v),k]):[[p(h),4]];
    let acc=0;
    for(const [v,k] of segs){if(v<=0)continue;o+=`<rect x="${x}" y="${y(acc+v)}" width="${bw}" height="${ph*v/100}" fill="${COL[k]}"><title>${esc(name)}: ${LAB[k]}: ${v.toFixed(2)}%</title></rect>`;acc+=v}
    o+=`<text transform="translate(${x+bw/2+4},${top+ph+6}) rotate(-45)" text-anchor="end" fill="#191919">${esc(name.length>14?name.slice(0,13)+'…':name)}<title>${esc(name)}</title></text>`;
  }
  o+=`<line x1="${left}" x2="${left}" y1="${top}" y2="${top+ph}" stroke="#999"/><line x1="${left}" x2="${wd-gap/2}" y1="${top+ph}" y2="${top+ph}" stroke="#999"/></svg>`;
  return o;
}
(function(){
  let s=0,h=0;const c=G.map(()=>[0,0,0,0]);
  for(const w of W){s+=w.s;h+=w.h;w.c.forEach((g,i)=>g.forEach((v,k)=>c[i][k]+=v))}
  document.getElementById('pooled').innerHTML=chart(`All wells (${s} reads screened)`,s,c,h);
  const items=[...document.querySelectorAll('#slist li')],box=document.getElementById('sample');
  function show(i){items.forEach(e=>e.classList.toggle('sel',+e.dataset.i===i));const w=W[i];
    box.innerHTML=chart(`${w.n} (${w.b}): ${w.s} screened of ${w.a} assigned`,w.s,w.c,w.h)}
  items.forEach(e=>e.onclick=()=>show(+e.dataset.i));
  if(W.length)show(0);
})();
</script></body></html>
"##);
    h
}
