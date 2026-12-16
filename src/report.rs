//! Result aggregation, TSV table and self-contained HTML report.

use crate::sample::RrnaCounts;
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
    pub rrna_groups: Vec<String>,
    pub rrna: Option<RrnaCounts>,
}

impl Results {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        wells: Vec<String>,
        barcodes: Vec<String>,
        assigned: Vec<u64>,
        genomes: Vec<String>,
        read_well: &[u32],
        status: &[Vec<u8>],
        rrna_groups: Vec<String>,
        rrna: Option<RrnaCounts>,
    ) -> Self {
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
        Results { wells, barcodes, assigned, screened, genomes, cat, nohit, rrna_groups, rrna }
    }

    pub fn tsv(&self) -> String {
        let mut s = String::from("Sample\tBarcode\tGenome\treads_assigned\treads_screened");
        for c in CATS {
            write!(s, "\t{c}").unwrap();
        }
        for c in CATS {
            write!(s, "\tpct_{c}").unwrap();
        }
        s.push_str("\thit_no_genomes\tpct_hit_no_genomes\thit_unique\thit_total\tpct_hit_unique\tpct_hit_total");
        if self.rrna.is_some() {
            s.push_str("\trrna_reads_tested\trrna_total\tpct_rrna_total");
            for g in &self.rrna_groups {
                write!(s, "\tpct_rrna_{g}").unwrap();
            }
        }
        s.push('\n');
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
                let c = self.cat[w][g];
                let (uniq, tot) = (c[1] + c[2], c[1] + c[2] + c[3] + c[4]);
                write!(s, "\t{}\t{:.2}\t{}\t{}\t{:.2}\t{:.2}", self.nohit[w], pct(self.nohit[w]), uniq, tot, pct(uniq), pct(tot)).unwrap();
                if let Some(r) = &self.rrna {
                    let b = r.basis[w];
                    let rp = |x: u64| if b == 0 { 0.0 } else { x as f64 * 100.0 / b as f64 };
                    write!(s, "\t{}\t{}\t{:.2}", b, r.total(w), rp(r.total(w))).unwrap();
                    for &x in &r.groups[w] {
                        write!(s, "\t{:.2}", rp(x)).unwrap();
                    }
                }
                s.push('\n');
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

/// `low` = wells with fewer screened reads are marked red (0 = no marking).
pub fn html(r: &Results, summary: &[(String, String)], low: usize) -> String {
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
.views{display:flex;gap:4px;margin:4px 0 8px}
.views button{font:inherit;padding:3px 10px;border:1px solid #bbb;background:#fff;border-radius:3px;cursor:pointer}
.views button.sel{background:#0571b0;border-color:#0571b0;color:#fff}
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
    h.push_str("<h2>Per sample</h2><p class=\"note\">Click a sample to show its chart.");
    if low > 0 {
        write!(h, " Samples in red have fewer than {} screened reads.", low).unwrap();
    }
    h.push_str("</p><div class=\"ps\"><ol id=\"slist\">");
    for w in 0..r.wells.len() {
        write!(h, "<li data-i=\"{w}\"{} title=\"{}\">{}</li>", if (r.screened[w] as usize) < low { " class=\"low\"" } else { "" }, esc(&r.barcodes[w]), esc(&r.wells[w])).unwrap();
    }
    h.push_str("</ol><div id=\"sample\"></div></div></div>\n<div>");

    // --- per-well heatmap (drawn by the script below)
    h.push_str("<h2>Per barcode</h2><div class=\"views\" id=\"views\"></div>");
    h.push_str("<div class=\"scale\"><span id=\"s0\">0%</span><div class=\"bar\"></div><span id=\"s1\">100%</span> (square-root scale)</div><p class=\"note\" id=\"vnote\"></p>");
    h.push_str("<div id=\"heat\"></div></div></div>\n");

    // --- data
    h.push_str("<script>\nconst G=[");
    for (g, name) in r.genomes.iter().enumerate() {
        write!(h, "{}{}", if g > 0 { "," } else { "" }, js_str(name)).unwrap();
    }
    h.push_str("];\nconst RG=[");
    if r.rrna.is_some() {
        for (g, name) in r.rrna_groups.iter().enumerate() {
            write!(h, "{}{}", if g > 0 { "," } else { "" }, js_str(name)).unwrap();
        }
    }
    write!(h, "];\nconst LOWN={low};\nconst RAMP=[").unwrap();
    for (i, c) in RAMP.iter().enumerate() {
        write!(h, "{}[{},{},{}]", if i > 0 { "," } else { "" }, c.0, c.1, c.2).unwrap();
    }
    h.push_str("];\nconst W=[\n");
    for w in 0..r.wells.len() {
        write!(h, "{{n:{},b:{},a:{},s:{},h:{},c:[", js_str(&r.wells[w]), js_str(&r.barcodes[w]), r.assigned[w], r.screened[w], r.nohit[w]).unwrap();
        for g in 0..ng {
            let c = r.cat[w][g];
            write!(h, "{}[{},{},{},{}]", if g > 0 { "," } else { "" }, c[1], c[2], c[3], c[4]).unwrap();
        }
        h.push(']');
        if let Some(rc) = &r.rrna {
            write!(h, ",rb:{},rg:[", rc.basis[w]).unwrap();
            for (g, x) in rc.groups[w].iter().enumerate() {
                write!(h, "{}{}", if g > 0 { "," } else { "" }, x).unwrap();
            }
            h.push(']');
        }
        h.push_str("},\n");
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
// --- heatmap: three views; colour = sqrt(value / scale max)
function colour(v,mx){
  const t=Math.sqrt(Math.min(Math.max(mx>0?v/mx:0,0),1))*(RAMP.length-1);
  const i=Math.min(Math.floor(t),RAMP.length-2),f=t-i,a=RAMP[i],b=RAMP[i+1];
  const c=a.map((x,k)=>Math.round(x+(b[k]-x)*f));
  return [`rgb(${c[0]},${c[1]},${c[2]})`,t>3.2];
}
const pc=(x,n)=>n?x*100/n:0;
const uniq=(w,g)=>pc(w.c[g][0]+w.c[g][1],w.s);
const tot=(w,g)=>pc(w.c[g][0]+w.c[g][1]+w.c[g][2]+w.c[g][3],w.s);
const multi=w=>pc(w.s-w.h-w.c.reduce((a,g)=>a+g[0]+g[1],0),w.s);
const rtot=w=>pc(w.rg.reduce((a,x)=>a+x,0),w.rb);
function tip(w,g){
  let t=`${w.n} / ${G[g]}\n`;
  for(let k=0;k<4;k++)t+=`${LAB[k]}: ${pc(w.c[g][k],w.s).toFixed(2)}%\n`;
  return t+`Unique (one genome): ${uniq(w,g).toFixed(2)}%\nTotal: ${tot(w,g).toFixed(2)}%`;
}
const VIEWS={
  unique:{label:'Unique',note:'Reads that hit only this genome (one or multiple hits), % of screened reads. Scale: 0 to the highest value in this view.',
    cols:[...G.map((g,i)=>({h:g,v:w=>uniq(w,i),t:w=>tip(w,i)})),{h:'Multi-genome',v:multi,t:w=>`${w.n}: reads that hit 2+ genomes`},{h:'No hit',v:w=>pc(w.h,w.s),t:w=>`${w.n}: ${w.h} reads hit no genome`}],max:null},
  total:{label:'Total',note:'All reads that hit this genome (one genome or several, one or multiple hits), % of screened reads.',
    cols:[...G.map((g,i)=>({h:g,v:w=>tot(w,i),t:w=>tip(w,i)})),{h:'No hit',v:w=>pc(w.h,w.s),t:w=>`${w.n}: ${w.h} reads hit no genome`}],max:100},
};
if(RG.length)VIEWS.rrna={label:'rRNA',note:'rRNA reads per group, % of the reads tested for rRNA.',
  cols:RG.map((g,i)=>({h:g,v:w=>pc(w.rg[i],w.rb),t:w=>`${w.n} / ${g}: ${w.rg[i]} of ${w.rb} reads tested`})),max:100};
function heat(view){
  const V=VIEWS[view];
  document.querySelectorAll('#views button').forEach(b=>b.classList.toggle('sel',b.dataset.v===view));
  let mx=V.max;
  if(mx===null){mx=0;for(const w of W)if(w.s)for(const c of V.cols)mx=Math.max(mx,c.v(w))}
  document.getElementById('s1').textContent=`${mx.toFixed(mx<10?2:1)}%`;
  document.getElementById('vnote').textContent=V.note+(RG.length?' The rRNA % column (0-100) is the same in every view.':'');
  const cell=(v,m,t)=>{const [bg,dark]=colour(v,m);return `<td class="v" style="background:${bg};color:${dark?'#fff':'#191919'}" title="${esc(t)}">${v.toFixed(1)}</td>`};
  let o='<table class="hm"><thead><tr><th>Well</th><th>Assigned</th><th>Screened</th>';
  if(RG.length)o+='<th class="g">rRNA %</th>';
  for(const c of V.cols)o+=`<th class="g">${esc(c.h)}</th>`;
  o+='</tr></thead><tbody>';
  for(const w of W){
    o+=`<tr${w.s<LOWN?' class="low"':''}><td class="w" title="${esc(w.b)}">${esc(w.n)}</td><td class="n">${w.a}</td><td class="n">${w.s}</td>`;
    if(RG.length)o+=cell(rtot(w),100,`${w.n}: rRNA ${w.rg.reduce((a,x)=>a+x,0)} of ${w.rb} reads tested\n`+RG.map((g,i)=>`${g}: ${pc(w.rg[i],w.rb).toFixed(2)}%`).join('\n'));
    for(const c of V.cols)o+=cell(c.v(w),mx,c.t(w));
    o+='</tr>';
  }
  document.getElementById('heat').innerHTML=o+'</tbody></table>';
}
document.getElementById('views').innerHTML=Object.entries(VIEWS).map(([k,v])=>`<button data-v="${k}">${v.label}</button>`).join('');
document.querySelectorAll('#views button').forEach(b=>b.onclick=()=>heat(b.dataset.v));
heat('unique');
</script></body></html>
"##);
    h
}
