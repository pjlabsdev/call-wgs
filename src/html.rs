//! `PREFIX.html`: the result page, built only from `PREFIX.json` and its report part
//! (`PREFIX.report.json`). One self-contained file (fonts embedded), German and English to switch,
//! light and dark, print with page numbers.
use serde_json::Value;

use crate::report::{REPO, thousands};

/// Author ORCID, as in CITATION.cff and the software report.
pub const ORCID: &str = "0009-0001-3351-1179";
const FONT400: &[u8] = include_bytes!("fonts/plex-mono-400.woff2");
const FONT500: &[u8] = include_bytes!("fonts/plex-mono-500.woff2");

fn esc(s: &str) -> String {
    s.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;").replace('"', "&quot;")
}

fn b64(d: &[u8]) -> String {
    const A: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut o = String::with_capacity(d.len() / 3 * 4 + 4);
    for c in d.chunks(3) {
        let n = (c[0] as u32) << 16 | (*c.get(1).unwrap_or(&0) as u32) << 8 | *c.get(2).unwrap_or(&0) as u32;
        for i in 0..4 {
            o.push(if i <= c.len() { A[(n >> (18 - 6 * i) & 63) as usize] as char } else { '=' });
        }
    }
    o
}

const CSS: &str = r#"
:root{--bg:#FAF9F5;--surface:#FFFFFF;--fg:#141413;--mut:#3F3E38;--soft-fg:#6E6C63;--line:#D8D5C7;--hair:rgba(216,213,199,.78);--acc:#a88600;--acc-t:#7A5A16;--ok:#248A3D;--okdot:#34C759;--warn:#8a6e00;--soft:#F2F0E8;--f1:#C2410C;--f2:#9A7400;--f3:#4D7C0F;--f4:#0E7490;--shadow:0 1px 2px rgba(20,20,19,.04),0 10px 28px rgba(20,20,19,.055);--r:14px;--ease:cubic-bezier(.22,.61,.36,1)}
@media (prefers-color-scheme:dark){:root{--bg:#1B1A19;--surface:#201F1E;--fg:#ECEBE6;--mut:#BCB9B0;--soft-fg:#A8A59C;--line:#383736;--hair:#383736;--acc-t:#D4AE5C;--ok:#30D158;--okdot:#30D158;--warn:#E38B69;--soft:#262524;--f1:#FB8A5C;--f2:#E3B341;--f3:#9BCB5A;--f4:#4FC3D9;--shadow:0 1px 2px rgba(0,0,0,.28),0 12px 30px rgba(0,0,0,.3)}}
@font-face{font-family:'IBM Plex Mono';font-weight:400;font-style:normal;font-display:swap;src:url(data:font/woff2;base64,F400) format('woff2')}
@font-face{font-family:'IBM Plex Mono';font-weight:500;font-style:normal;font-display:swap;src:url(data:font/woff2;base64,F500) format('woff2')}
*{box-sizing:border-box}
html{-webkit-text-size-adjust:100%}
body{margin:0;background:var(--bg);color:var(--fg);font:400 14px/1.6 'IBM Plex Mono',ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;-webkit-font-smoothing:antialiased}
.bar{position:sticky;top:0;z-index:5;background:color-mix(in srgb,var(--bg) 82%,transparent);-webkit-backdrop-filter:saturate(180%) blur(18px);backdrop-filter:saturate(180%) blur(18px);border-bottom:1px solid var(--hair)}
.bar-in{max-width:1000px;margin:0 auto;padding:12px 24px;display:flex;align-items:center;justify-content:space-between;gap:16px}
.brand{font-weight:500;letter-spacing:.02em;font-size:13px}.brand i{font-style:normal;color:var(--acc-t)}
.seg{display:inline-flex;background:var(--soft);border:1px solid var(--hair);border-radius:999px;padding:3px;gap:2px}
.seg button,.seg label{font:inherit;font-size:12px;font-weight:500;background:none;border:0;border-radius:999px;color:var(--soft-fg);padding:5px 14px;cursor:pointer;transition:background 140ms var(--ease),color 140ms var(--ease)}
.seg button:hover,.seg label:hover{color:var(--fg)}
body:has(#L-de:checked) nav.lang label[for=L-de],body:has(#L-en:checked) nav.lang label[for=L-en],body:has(#T-r:checked) nav.tabs label[for=T-r],body:has(#T-d:checked) nav.tabs label[for=T-d]{background:var(--surface);color:var(--fg);box-shadow:0 1px 2px rgba(20,20,19,.12)}
main{max-width:1000px;margin:0 auto;padding:40px 24px 64px}
input.sw{position:absolute;opacity:0;width:1px;height:1px;pointer-events:none}body:has(#L-de:checked) main.l-en,body:has(#L-en:checked) main.l-de{display:none}
body:has(#T-r:checked) section.tab-d,body:has(#T-d:checked) section.tab-r{display:none}body:has(input.sw:focus-visible) .seg{outline:2px solid var(--acc);outline-offset:2px}
.eyebrow{font-size:12px;font-weight:500;letter-spacing:.1em;text-transform:uppercase;color:var(--acc-t);margin-bottom:8px}
h1{font-size:30px;line-height:1.2;font-weight:500;margin:0;letter-spacing:-.01em}
h2{font-size:12px;font-weight:500;letter-spacing:.1em;text-transform:uppercase;color:var(--soft-fg);margin:40px 0 12px}
nav.tabs{margin:28px 0 4px}
.ruo{font-size:11px;font-weight:500;letter-spacing:.06em;text-transform:uppercase;color:var(--acc-t);border:1px solid color-mix(in srgb,var(--acc) 40%,transparent);border-radius:999px;display:inline-block;padding:3px 12px;margin:0 0 22px}
.head{display:grid;grid-template-columns:repeat(4,1fr);gap:1px;margin-top:22px;background:var(--hair);border:1px solid var(--hair);border-radius:var(--r);box-shadow:var(--shadow);overflow:hidden}
.head div{padding:12px 16px;background:var(--surface);min-width:0}.head div.w2{grid-column:span 2}
.head span{display:block;font-size:11px;letter-spacing:.06em;text-transform:uppercase;color:var(--soft-fg)}.head b{display:block;font-weight:500;font-size:13px;margin-top:3px;overflow-wrap:anywhere}.head b span.nw{display:inline-block;max-width:100%;box-sizing:border-box;padding-left:2ch;text-indent:-2ch;font-size:inherit;letter-spacing:normal;text-transform:none;color:inherit;margin:0}
.cards{display:grid;grid-template-columns:repeat(4,1fr);gap:14px;margin-top:28px}
.card{background:var(--surface);border:1px solid var(--hair);border-radius:var(--r);padding:18px 18px 16px;box-shadow:var(--shadow)}
.card b{display:block;font-size:26px;line-height:1.15;font-weight:500;letter-spacing:-.01em}
.card span{display:block;margin-top:6px;color:var(--soft-fg);font-size:12px;line-height:1.4}
.card.w b{color:var(--warn)}
.panel{background:var(--surface);border:1px solid var(--hair);border-radius:var(--r);box-shadow:var(--shadow);padding:6px 20px;overflow-x:auto}
.panel.fig{padding:16px 20px 10px}
table{width:100%;border-collapse:collapse}
th{font-weight:500;text-align:left;color:var(--soft-fg);font-size:11px;letter-spacing:.06em;text-transform:uppercase;border-bottom:1px solid var(--line);padding:12px 12px 10px 0}
td{border-bottom:1px solid var(--hair);padding:11px 12px 11px 0;vertical-align:top}
tr:last-child td{border-bottom:0}
td.g{font-weight:500;white-space:nowrap}
table.mx td,table.mx th{text-align:center;padding:10px 8px}table.mx th{text-transform:none;font-size:12px}table.mx td:first-child,table.mx th:first-child{text-align:left}
table.mx td.hit{outline:2px solid var(--acc);outline-offset:-3px;border-radius:6px}table.mx td.hit.unc{outline-style:dashed}
table.mx .dx{display:block;color:var(--soft-fg)}table.mx .dx.on{color:var(--fg);font-weight:500}table.mx2{margin-top:18px;border-top:1px solid var(--line)}table.mx small{display:block;font-size:11px;font-weight:400;color:var(--soft-fg)}
td.n,th.n{text-align:right;white-space:nowrap}.panel+.panel{margin-top:12px}th:last-child,td:last-child{padding-right:0}
tr.absent td{color:var(--soft-fg)}tr.absent td.g{font-weight:400}
.copies{display:grid;grid-template-columns:repeat(auto-fill,minmax(min(19em,100%),1fr));gap:6px 28px}
.full{display:block;color:var(--soft-fg);font-size:12px}
.nm{white-space:nowrap;font-weight:500;letter-spacing:.01em}.nm .gn{color:var(--soft-fg);font-weight:400}
.fd{-webkit-print-color-adjust:exact;print-color-adjust:exact}
.fd.k1{color:var(--f1)}.fd.k2{color:var(--f2)}.fd.k3{color:var(--f3)}
.fd.off{color:var(--soft-fg);font-weight:400}
.note{color:var(--soft-fg);font-size:12px;line-height:1.55}
.warn{color:var(--warn)}
.ok{color:var(--ok)}
a{color:var(--acc-t);text-decoration:none}a:hover{text-decoration:underline}
.alert{margin:22px 0 0;padding:12px 16px;border-radius:var(--r);background:color-mix(in srgb,var(--acc) 12%,var(--surface));border:1px solid color-mix(in srgb,var(--acc) 40%,transparent);font-size:12px;line-height:1.55}
.kv{color:var(--mut);font-size:12px;margin:10px 0}
.kv b{color:var(--fg);font-weight:500}
ul.find{list-style:none;padding:0;margin:0}ul.find li{padding:10px 0;border-bottom:1px solid var(--hair);font-size:13px}ul.find li:last-child{border-bottom:0}
.lv{display:inline-block;width:8px;height:8px;border-radius:50%;margin-right:10px;border:1px solid var(--okdot);vertical-align:1px;-webkit-print-color-adjust:exact;print-color-adjust:exact}.lv.certain{background:var(--okdot)}.lv.partial{background:linear-gradient(90deg,var(--okdot) 50%,transparent 50%)}.lv.none{border-color:var(--line)}
details{background:var(--surface);border:1px solid var(--hair);border-radius:var(--r);margin:0 0 10px;padding:0 20px;box-shadow:0 1px 2px rgba(20,20,19,.04);transition:box-shadow 220ms var(--ease)}
details[open]{box-shadow:var(--shadow);padding-bottom:12px}
summary{cursor:pointer;list-style:none;padding:14px 0;display:flex;align-items:baseline;gap:12px;flex-wrap:wrap}summary::-webkit-details-marker{display:none}
summary:after{content:'';margin-left:auto;width:7px;height:7px;border-right:1.5px solid var(--soft-fg);border-bottom:1.5px solid var(--soft-fg);transform:rotate(-45deg);transition:transform 220ms var(--ease);align-self:center}
details[open] summary:after{transform:rotate(45deg)}
summary b{font-weight:500;min-width:6em}summary .c{color:var(--soft-fg);font-size:12px}
h4.ah{font-size:12px;font-weight:500;letter-spacing:.1em;text-transform:uppercase;color:var(--acc-t);margin:18px 0 2px;padding-top:12px;border-top:1px solid var(--hair)}details h4.ah:first-of-type{border-top:0;padding-top:0}
.legend{background:var(--surface);border:1px solid var(--hair);border-radius:var(--r);box-shadow:var(--shadow);padding:16px 20px 6px;margin:0 0 14px;overflow-x:auto}.legend .note{margin:2px 0 10px}.legend h3{font-size:12px;font-weight:500;letter-spacing:.06em;text-transform:uppercase;color:var(--soft-fg);margin:0 0 6px}
.alist{font-size:12px;color:var(--mut);margin:4px 0 10px;overflow-wrap:anywhere}.alist b{color:var(--fg);font-weight:500}
svg{-webkit-print-color-adjust:exact;print-color-adjust:exact;display:block;max-width:100%;height:auto;overflow:visible}
svg text{font-family:'IBM Plex Mono',ui-monospace,monospace}
@media (max-width:720px){.panel svg:not(.fdia){min-width:640px;max-width:none}}
svg.fdia{margin:6px 0 10px}
svg.fdia .fn{font:500 18px 'IBM Plex Mono',ui-monospace,monospace;fill:var(--fg)}svg.fdia .fg{fill:var(--soft-fg);font-weight:400}
svg.fdia .br,svg.fdia .ln{fill:none!important;stroke-width:1.6;stroke-linejoin:round;stroke-linecap:round}
svg.fdia .k1{stroke:var(--f1);fill:var(--f1)}svg.fdia .k2{stroke:var(--f2);fill:var(--f2)}svg.fdia .k3{stroke:var(--f3);fill:var(--f3)}
svg.fdia tspan.fk1{fill:var(--f1)}svg.fdia tspan.fk2{fill:var(--f2)}svg.fdia tspan.fk3{fill:var(--f3)}svg.fdia tspan.off{fill:var(--soft-fg);font-weight:400}
svg.fdia .br.off,svg.fdia .ln.off{stroke:var(--line);stroke-dasharray:3 3}svg.fdia circle.off{fill:var(--line);stroke:none}svg.fdia circle{stroke:none}
svg.fdia .lb{font:400 12px 'IBM Plex Mono',ui-monospace,monospace;fill:var(--mut)}svg.fdia .lb.off{fill:var(--soft-fg)}
svg .ax{font-size:11px;fill:var(--soft-fg)}svg .axt{font-size:11px;fill:var(--soft-fg);letter-spacing:.06em}
svg .grid{stroke:var(--line);stroke-width:1}svg .band{fill:var(--soft)}
svg .dot.ok{fill:var(--okdot)}svg .dot.bad{fill:var(--warn)}svg .dot.zero{fill:var(--surface);stroke:var(--soft-fg);stroke-width:1.4}
svg .vl{font-size:11px;fill:var(--mut);font-weight:500}svg .vl.bad{fill:var(--warn)}
svg .gb{stroke-width:1.4}svg .gb.a{fill:color-mix(in srgb,var(--f4) 16%,var(--surface));stroke:var(--f4)}svg .gb.b{fill:color-mix(in srgb,var(--acc) 18%,var(--surface));stroke:var(--acc)}svg .gb.no{fill:none;stroke:var(--line);stroke-dasharray:4 3}
svg .gt{font-size:11px;font-weight:500;fill:var(--fg)}svg .gt.no{fill:var(--soft-fg);font-weight:400}svg .gc{font-size:11px;fill:var(--mut)}svg .gc.bad{fill:var(--warn);font-weight:500}
svg .sep{stroke:var(--soft-fg);stroke-dasharray:2 3}svg .fw{stroke:var(--fg);stroke-width:2}
svg .rb.r-gene{fill:var(--soft-fg)}svg .rb.r-3{fill:var(--f1)}svg .rb.r-5{fill:var(--f2)}svg .rb.r-7{fill:var(--f3)}
.keys{display:flex;flex-wrap:wrap;gap:6px 18px;font-size:11px;color:var(--soft-fg);margin:6px 0 4px}.keys i{display:inline-block;width:12px;height:12px;border-radius:3px;vertical-align:-2px;margin-right:6px;border:1.4px solid;-webkit-print-color-adjust:exact;print-color-adjust:exact}
.keys i.a{background:color-mix(in srgb,var(--f4) 16%,var(--surface));border-color:var(--f4)}.keys i.b{background:color-mix(in srgb,var(--acc) 18%,var(--surface));border-color:var(--acc)}.keys i.no{border-color:var(--line);border-style:dashed}.keys i.fw{border:0;border-top:2px solid var(--fg);border-radius:0;height:6px}
.keys i.ok{background:var(--okdot);border-color:var(--okdot);border-radius:50%}.keys i.bad{background:var(--warn);border-color:var(--warn);border-radius:50%}.keys i.band{background:var(--soft);border-color:var(--line)}
.prose{padding:8px 20px}.prose p,.prose li{margin:10px 0;color:var(--mut);font-size:13px;line-height:1.65}.prose ul{padding-left:18px}
.tip{cursor:help;text-decoration:underline dotted color-mix(in srgb,var(--soft-fg) 70%,transparent);text-underline-offset:3px;text-decoration-thickness:1px;outline:none}.tip:focus-visible{outline:2px solid var(--acc);outline-offset:2px;border-radius:3px}
#tt{position:fixed;z-index:50;max-width:min(420px,calc(100vw - 24px));background:var(--fg);color:var(--bg);font:400 11.5px/1.55 'IBM Plex Mono',ui-monospace,monospace;letter-spacing:0;text-transform:none;white-space:pre-line;padding:10px 12px;border-radius:10px;box-shadow:0 8px 28px rgba(20,20,19,.22);pointer-events:none;opacity:0;transform:translateY(2px);transition:opacity 120ms var(--ease),transform 120ms var(--ease)}#tt.on{opacity:1;transform:none}
footer{margin-top:48px;border-top:1px solid var(--line);padding-top:18px;color:var(--soft-fg);font-size:12px}
footer p{margin:6px 0}
@page{size:A4;margin:16mm 14mm 18mm;@bottom-right{content:counter(page) ' / ' counter(pages);font:400 9px 'IBM Plex Mono',monospace;color:#6E6C63}@bottom-left{content:'call-wgs · RUO';font:400 9px 'IBM Plex Mono',monospace;color:#6E6C63}}
@media print{.bar,nav.tabs{display:none}section.tab-r,section.tab-d{display:block!important}section.tab-d{break-before:page}summary:after{display:none}#tt{display:none}.tip{text-decoration:none}:root{--bg:#fff;--surface:#fff;--fg:#141413;--mut:#3F3E38;--soft-fg:#6E6C63;--line:#D8D5C7;--hair:rgba(216,213,199,.78);--acc-t:#7A5A16;--ok:#248A3D;--okdot:#34C759;--warn:#8a6e00;--soft:#F2F0E8;--f1:#C2410C;--f2:#9A7400;--f3:#4D7C0F;--f4:#0E7490;--shadow:none}main{padding:0;max-width:none}a{color:inherit}tr,summary,.kv,svg{break-inside:avoid}h2,h4{break-after:avoid}body{font-size:11px}.card,.panel,details,.legend{box-shadow:none}.head{grid-template-columns:repeat(4,1fr)}}
@media (max-width:720px){.cards{grid-template-columns:repeat(2,1fr)}h1{font-size:24px}.panel,details{padding-left:14px;padding-right:14px}#tt{max-width:calc(100vw - 16px)}.head{grid-template-columns:repeat(2,1fr)}}
"#;

const JS: &str = r#"
// the switches work without JavaScript (radio fields and CSS); the script only remembers the language
const L=document.getElementById('L-de'),E=document.getElementById('L-en');
try{const s=localStorage.getItem('call-wgs-lang');if(s==='de')L.checked=true;if(s==='en')E.checked=true}catch(e){}
function lang(){const l=L.checked?'de':'en';document.documentElement.lang=l;try{localStorage.setItem('call-wgs-lang',l)}catch(e){}}
[L,E].forEach(x=>x.addEventListener('change',lang));lang();
document.querySelectorAll('#T-r,#T-d').forEach(x=>x.addEventListener('change',()=>scrollTo(0,0)));
const tt=document.createElement('div');tt.id='tt';tt.setAttribute('role','tooltip');document.body.appendChild(tt);let cur=null;
function showT(el){cur=el;tt.textContent=el.dataset.tip;tt.classList.add('on');const r=el.getBoundingClientRect(),w=tt.offsetWidth,h=tt.offsetHeight;let x=Math.min(Math.max(8,r.left),innerWidth-w-8),y=r.bottom+8;if(y+h>innerHeight-8)y=Math.max(8,r.top-h-8);tt.style.left=x+'px';tt.style.top=y+'px'}
function hideT(){cur=null;tt.classList.remove('on')}
document.addEventListener('pointerover',e=>{if(e.pointerType!=='mouse')return;const el=e.target.closest('[data-tip]');if(el&&el!==cur)showT(el);else if(!el&&cur)hideT()});
document.addEventListener('focusin',e=>{const el=e.target.closest('[data-tip]');if(el)showT(el)});document.addEventListener('focusout',hideT);
document.addEventListener('click',e=>{const el=e.target.closest('[data-tip]');if(el&&el.tagName!=='A')showT(el);else if(!el)hideT()});
addEventListener('scroll',hideT,{passive:true});addEventListener('keydown',e=>{if(e.key==='Escape')hideT()});
addEventListener('beforeprint',()=>document.querySelectorAll('details').forEach(d=>d.open=true));
"#;

fn val(v: &Value) -> String {
    match v {
        Value::Null => "-".into(),
        Value::String(s) => s.clone(),
        Value::Bool(b) => if *b { "✓".into() } else { "✗".into() },
        x => x.to_string(),
    }
}

/// a label with an explanation shown on hover, focus or tap
fn tip(text: &str, explain: &str) -> String {
    format!("<span class=\"tip\" tabindex=\"0\" data-tip=\"{}\">{text}</span>", esc(explain))
}


fn num(v: &Value) -> f64 {
    v.as_f64().unwrap_or(0.0)
}

/// round axis values from 0 up to at most top: steps of 1, 2 or 5 times a power of ten
fn ticks(top: f64) -> Vec<f64> {
    let raw = (top / 4.0).max(1e-9);
    let p = 10f64.powf(raw.log10().floor());
    let step = [1.0, 2.0, 5.0, 10.0].iter().map(|m| m * p).find(|s| *s >= raw).unwrap();
    (0..).map(|i| i as f64 * step).take_while(|v| *v <= top).collect()
}

/// the smallest round axis end (1, 2 or 5 times a power of ten, or a multiple of the step) at or above v
fn axis_top(v: f64) -> f64 {
    let v = v.max(1.0);
    let p = 10f64.powf(v.log10().floor());
    [1.0, 2.0, 2.5, 5.0, 10.0].iter().map(|m| m * p).find(|s| *s >= v).unwrap()
}

/// bars over a value axis: (label, value) in order; `every`: which labels are written
fn bars(rows: &[(String, f64)], cls: &dyn Fn(usize) -> &'static str, every: usize, xt: &str, yt: &str) -> String {
    let top = axis_top(rows.iter().map(|r| r.1).fold(0.0, f64::max));
    let (l, wd, y0, h) = (84.0, 790.0, 190.0, 170.0);
    let y = |v: f64| y0 - v / top * h;
    let w = wd / rows.len().max(1) as f64;
    let mut o = format!("<svg viewBox=\"0 0 900 240\" role=\"img\" aria-label=\"{}\">", esc(xt));
    for v in ticks(top) {
        o.push_str(&format!("<line class=\"grid\" x1=\"{l}\" y1=\"{0:.1}\" x2=\"{1:.1}\" y2=\"{0:.1}\"/><text class=\"ax\" x=\"{2:.1}\" y=\"{3:.1}\" text-anchor=\"end\">{4}</text>", y(v), l + wd, l - 6.0, y(v) + 4.0, thousands(v as u64)));
    }
    for (i, (name, v)) in rows.iter().enumerate() {
        let x = l + i as f64 * w;
        if *v > 0.0 {
            o.push_str(&format!("<rect class=\"{}\" x=\"{:.1}\" y=\"{:.1}\" width=\"{:.1}\" height=\"{:.1}\"><title>{}: {}</title></rect>", cls(i), x + w * 0.1, y(*v), w * 0.8, y0 - y(*v), esc(name), if v.fract() == 0.0 { thousands(*v as u64) } else { format!("{v}") }));
        }
        if i % every == 0 && !name.is_empty() {
            o.push_str(&format!("<text class=\"ax\" x=\"{:.1}\" y=\"{}\" text-anchor=\"middle\">{}</text>", x + w / 2.0, y0 + 16.0, esc(name)));
        }
    }
    o.push_str(&format!(
        "<line class=\"axl\" x1=\"{l}\" y1=\"{y0}\" x2=\"{:.1}\" y2=\"{y0}\"/><line class=\"axl\" x1=\"{l}\" y1=\"{y0}\" x2=\"{l}\" y2=\"{:.1}\"/><text class=\"axt\" x=\"{:.1}\" y=\"232\" text-anchor=\"middle\">{}</text><text class=\"axt\" transform=\"translate(14,{:.1}) rotate(-90)\" text-anchor=\"middle\">{}</text></svg>",
        l + wd, y0 - h, l + wd / 2.0, esc(xt), y0 - h / 2.0, esc(yt)
    ));
    o
}

fn short(contig: &str) -> String {
    contig.strip_prefix("chr").unwrap_or(contig).to_string()
}

/// letters of the report number
fn number(rep: &Value) -> &'static str {
    if rep["schema"] == crate::sv::SCHEMA { "SV" } else if rep["schema"] == crate::cnv::SCHEMA { "CNV" } else { "CALL" }
}

/// two bars per length class: deletions, and everything that adds or turns sequence
fn fig_sizes(rep: &Value, de: bool) -> String {
    let mut rows = vec![];
    for (i, f) in rep["size_from"].as_array().into_iter().flatten().enumerate() {
        let at = |k: &str| rep[k]["sizes"][i].as_f64().unwrap_or(0.0);
        rows.push((thousands(f.as_u64().unwrap_or(0)), at("deletion")));
        rows.push((String::new(), at("insertion") + at("duplication") + at("inversion")));
    }
    bars(&rows, &|i| if i % 2 == 0 { "vr" } else { "va" }, 2, if de { "Länge in Basen, ab" } else { "length in bases, from" }, if de { "Varianten" } else { "variants" })
}

/// copies along the genome: one point per million bases, chromosomes in turn, coloured against the
/// normal number
fn fig_profile(rep: &Value, de: bool) -> String {
    let cs: Vec<&Value> = rep["contigs"].as_array().into_iter().flatten().collect();
    let len = |c: &Value| c["profile"].as_array().map_or(0, |p| p.len()) as f64;
    let total: f64 = cs.iter().map(|c| len(c)).sum::<f64>().max(1.0);
    let (l, wd, y0, h, top) = (60.0, 820.0, 190.0, 170.0, 6.0);
    let y = |v: f64| y0 - v.min(top) / top * h;
    let mut o = format!("<svg viewBox=\"0 0 900 240\" role=\"img\" aria-label=\"{}\">", if de { "Kopien entlang des Genoms" } else { "copies along the genome" });
    for v in 0..=6 {
        o.push_str(&format!("<line class=\"grid\" x1=\"{l}\" y1=\"{0:.1}\" x2=\"{1:.1}\" y2=\"{0:.1}\"/><text class=\"ax\" x=\"{2:.1}\" y=\"{3:.1}\" text-anchor=\"end\">{v}</text>", y(v as f64), l + wd, l - 6.0, y(v as f64) + 4.0));
    }
    let mut at = 0.0;
    let mut last = f64::MIN;
    for (i, c) in cs.iter().enumerate() {
        let name = short(&val(&c["contig"]));
        let normal = match name.as_str() { "X" => num(&rep["ploidy_x"]), "Y" => num(&rep["ploidy_y"]), _ => 2.0 };
        let (x0, x1) = (l + at / total * wd, l + (at + len(c)) / total * wd);
        if i > 0 {
            o.push_str(&format!("<line class=\"sep\" x1=\"{x0:.1}\" y1=\"{:.1}\" x2=\"{x0:.1}\" y2=\"{y0}\"/>", y0 - h));
        }
        for (j, v) in c["profile"].as_array().into_iter().flatten().enumerate() {
            let Some(v) = v.as_f64() else { continue };
            o.push_str(&format!("<circle class=\"{}\" cx=\"{:.1}\" cy=\"{:.1}\" r=\"2\"><title>{} {} Mb: {v}</title></circle>", if (v - normal).abs() > 0.5 { "va" } else { "vr" }, l + (at + j as f64 + 0.5) / total * wd, y(v), esc(&name), j + 1));
        }
        let mid = (x0 + x1) / 2.0;
        // names that would touch their neighbour are left out
        if mid - last > 8.0 * (name.len() as f64 + 1.0) {
            o.push_str(&format!("<text class=\"ax\" x=\"{mid:.1}\" y=\"{}\" text-anchor=\"middle\">{}</text>", y0 + 16.0, esc(&name)));
            last = mid;
        }
        at += len(c);
    }
    o.push_str(&format!(
        "<line class=\"axl\" x1=\"{l}\" y1=\"{y0}\" x2=\"{:.1}\" y2=\"{y0}\"/><line class=\"axl\" x1=\"{l}\" y1=\"{y0}\" x2=\"{l}\" y2=\"{:.1}\"/><text class=\"axt\" x=\"{:.1}\" y=\"232\" text-anchor=\"middle\">{}</text><text class=\"axt\" transform=\"translate(14,{:.1}) rotate(-90)\" text-anchor=\"middle\">{}</text></svg>",
        l + wd, y0 - h, l + wd / 2.0, if de { "Chromosom" } else { "chromosome" }, y0 - h / 2.0, if de { "Kopien" } else { "copies" }
    ));
    o
}

/// read depth per chromosome
fn fig_depth(rep: &Value, de: bool) -> String {
    let rows: Vec<(String, f64)> = rep["contigs"].as_array().into_iter().flatten().filter(|c| !matches!(short(&val(&c["contig"])).as_str(), "M" | "MT")).map(|c| (short(&val(&c["contig"])), num(&c["depth"]))).collect();
    bars(&rows, &|_| "vr", 1, if de { "Chromosom" } else { "chromosome" }, if de { "Tiefe (x)" } else { "depth (x)" })
}

/// indels by length, deletions left, insertions right, without a bar at 0
fn fig_lengths(rep: &Value, de: bool) -> String {
    let m: std::collections::HashMap<i64, f64> = rep["indel_lengths"].as_array().into_iter().flatten().map(|x| (x[0].as_i64().unwrap_or(0), num(&x[1]))).collect();
    let rows: Vec<(String, f64)> = (-30..=30).map(|l: i64| (l.to_string(), if l == 0 { 0.0 } else { m.get(&l).copied().unwrap_or(0.0) })).collect();
    bars(&rows, &|i| if i < 30 { "vr" } else { "va" }, 5, if de { "Länge in Basen" } else { "length in bases" }, if de { "Indels" } else { "indels" })
}

/// allele fraction of the heterozygous SNVs
fn fig_af(rep: &Value, de: bool) -> String {
    let c: Vec<f64> = rep["het_snv_allele_fraction"]["counts"].as_array().map(|a| a.iter().map(num).collect()).unwrap_or_default();
    let n = c.len().max(1) as f64;
    let rows: Vec<(String, f64)> = c.iter().enumerate().map(|(i, v)| (format!("{:.0}-{:.0} %", 100.0 * i as f64 / n, 100.0 * (i + 1) as f64 / n), *v)).collect();
    bars(&rows, &|_| "va", 2, if de { "Anteil der Reads mit der Variante" } else { "fraction of reads with the variant" }, if de { "heterozygote SNVs" } else { "heterozygous SNVs" })
}

fn fig_gq(rep: &Value, de: bool) -> String {
    let c: Vec<f64> = rep["genotype_quality"]["counts"].as_array().map(|a| a.iter().map(num).collect()).unwrap_or_default();
    let last = c.len().saturating_sub(1);
    let rows: Vec<(String, f64)> = c.iter().enumerate().map(|(i, v)| (if i == last { format!("{}+", i * 10) } else { format!("{}-{}", i * 10, i * 10 + 9) }, *v)).collect();
    bars(&rows, &|_| "vr", 1, if de { "Genotyp-Qualität GQ (Phred)" } else { "genotype quality GQ (Phred)" }, if de { "Varianten" } else { "variants" })
}

/// the whole page body in one language
fn one(rep: &Value, part: &Value, log: &[Value], de: bool) -> String {
    let t = |d: &'static str, e: &'static str| if de { d } else { e };
    let sv = rep["schema"] == crate::sv::SCHEMA;
    let cnv = rep["schema"] == crate::cnv::SCHEMA;
    let m = part["messages"][if de { "de" } else { "en" }].as_str().unwrap_or("").to_string();
    let r = |x: &Value| {
        let s = esc(&crate::report::resolve(&m, x));
        // the link of the method line
        s.replace(REPO, &format!("<a href=\"{REPO}\">{REPO}</a>"))
    };
    let k = |key: &str| r(&serde_json::json!({"key": key}));
    let empty = vec![];
    let list = |v: &Value| v.as_array().unwrap_or(&empty).clone();
    let cell = |c: &Value| if c.is_object() { r(c) } else if let Some(n) = c.as_u64() { thousands(n) } else { esc(&val(c)) };
    let h = &part["head"];
    let mut o = String::new();
    let sample = h["sample"].as_str().unwrap_or("");
    o.push_str(&format!("<div class=\"ruo\">{}</div>\n<div class=\"eyebrow\">{}</div><h1>{}</h1>\n", t("Nur für Forschung (RUO)", "Research use only (RUO)"), r(&h["title"]), esc(sample)));
    let inputs = list(&h["inputs"]);
    let in_tip = inputs.iter().map(|x| format!("{} · {} bytes · crc32 {} ({})", val(&x["name"]), val(&x["bytes"]), val(&x["crc32"]), val(&x["crc32_scope"]))).collect::<Vec<_>>().join("\n");
    let secs = h["runtime_s"].as_f64();
    let cells = [
        (tip(t("Probe", "Sample"), t("SM der ersten @RG-Zeile der Eingabe oder --sample.", "SM of the first @RG line of the input, or --sample.")), esc(sample)),
        (tip(t("Berichtsnummer", "Report number"), t("Prüfsumme (CRC32) der Ergebnisdatei: gleiches Ergebnis, gleiche Nummer.", "Checksum (CRC32) of the result file: same result, same number.")), format!("{}-{}", number(rep), esc(&val(&h["result"]["crc32"]).to_uppercase()))),
        (tip(t("Eingabe", "Input"), &in_tip), format!("{} <span class=\"nw\">·&nbsp;{}</span> <span class=\"nw\">·&nbsp;{}</span>", esc(&val(&rep["input"])), esc(&val(&rep["reference"]["build"])), esc(&val(&rep["reference"]["name"])))),
        (t("Bereich", "Regions").into(), if rep["regions"].is_string() { t("alle Chromosomen", "all chromosomes").into() } else { esc(&list(&rep["regions"]).iter().map(val).collect::<Vec<_>>().join(", ")) }),
        (t("Laufzeit", "Run time").into(), secs.map(|s| if s >= 120.0 { format!("{:.1} min", s / 60.0) } else { format!("{s:.1} s") }).unwrap_or("-".into())),
        (tip("Software", &format!("commit {}", val(&h["commit"]))), format!("call-wgs {}", esc(&val(&rep["version"])))),
        (
            tip(t("Qualität", "Quality"), t("Bestanden, wenn alle Prüfungen der Tabelle „Qualität des Laufs“ erfüllt sind.", "Passed when all checks of the table “Run quality” are met.")),
            if part["quality"]["ok"] == true { format!("<span class=\"ok\">{}</span>", t("bestanden", "passed")) } else { format!("<span class=\"warn\">{}</span>", t("eingeschränkt", "limited")) },
        ),
    ];
    o.push_str("<div class=\"head\">");
    for (i, (a, b)) in cells.into_iter().enumerate() {
        o.push_str(&format!("<div{}><span>{a}</span><b>{b}</b></div>", if i == 2 { " class=\"w2\"" } else { "" }));
    }
    o.push_str("</div>\n");
    o.push_str(&format!("<nav class=\"tabs seg\"><label for=\"T-r\" data-tab=\"r\">{}</label><label for=\"T-d\" data-tab=\"d\">{}</label></nav>\n<section class=\"tab-r\">\n", t("Ergebnis", "Result"), t("Details", "Details")));

    let card = |big: String, label: String| format!("<div class=\"card\"><b>{big}</b><span>{label}</span></div>");
    let opt = |v: &Value| v.as_f64().map(|x| format!("{x:.2}")).unwrap_or("-".into());
    o.push_str("<div class=\"cards\">");
    if sv {
        for x in crate::svreport::KINDS {
            o.push_str(&card(cell(&rep[x]["n"]), k(&format!("k-{x}"))));
        }
    } else if cnv {
        for x in crate::cnvreport::KINDS {
            o.push_str(&card(cell(&rep[x]["n"]), k(&format!("k-{x}"))));
        }
        o.push_str(&card(if rep["copies_x"].is_number() { cell(&rep["ploidy_x"]) } else { "-".into() }, t("Kopien X", "copies of X").into()));
        o.push_str(&card(if rep["copies_y"].is_number() { cell(&rep["ploidy_y"]) } else { "-".into() }, t("Kopien Y", "copies of Y").into()));
    } else {
    o.push_str(&card(cell(&rep["snv"]["n"]), "SNV".into()));
    o.push_str(&card(cell(&rep["indel"]["n"]), t("kleine Indels", "small indels").into()));
    o.push_str(&card(opt(&rep["ts_tv"]), tip("Ts/Tv", t("Transitionen (A↔G, C↔T) je Transversion. Echte Varianten liegen im ganzen Genom bei etwa 2,0 bis 2,1, zufällige Fehler bei 0,5.", "Transitions (A↔G, C↔T) per transversion. True variants are at about 2.0 to 2.1 in the whole genome, random errors at 0.5."))));
    o.push_str(&card(opt(&rep["het_hom"]), tip(t("het/hom der SNVs", "het/hom of the SNVs"), t("Heterozygote je homozygoter SNV; hängt von der Herkunft ab.", "Heterozygous per homozygous SNV; depends on ancestry."))));
    }
    o.push_str("</div>\n");
    for l in list(&part["limits"]).iter().filter(|l| l["sample"] == true) {
        o.push_str(&format!("<div class=\"alert\">{}</div>\n", r(&l["text"])));
    }
    o.push_str(&format!("<h2>{}</h2>\n<div class=\"panel\"><ul class=\"find\">\n", k("sec-findings")));
    for f in list(&part["findings"]) {
        o.push_str(&format!("<li><span class=\"lv {}\"></span>{}</li>\n", f["certainty"]["level"].as_str().unwrap_or("none"), r(&f["text"])));
    }
    o.push_str("</ul></div>\n");
    let fig = |title: String, svg: String, keys: &[(&str, &str)], note: &str| {
        let keys: String = keys.iter().map(|(c, x)| format!("<span><i class=\"{c}\"></i>{x}</span>")).collect();
        format!("<h2>{title}</h2>\n<div class=\"panel fig\">{svg}<div class=\"keys\">{keys}</div><p class=\"note\">{note}</p></div>\n")
    };
    if sv {
        o.push_str(&fig(k("c-sizes"), fig_sizes(rep, de), &[("vr", t("Deletion", "deletion")), ("va", t("Insertion, Duplikation, Inversion", "insertion, duplication, inversion"))], t("Zahl der Varianten je Längenklasse; die Zahl unter jedem Balkenpaar ist ihre untere Grenze. Der Anstieg bei 300 Basen kommt von beweglichen Alu-Elementen.", "Number of variants per length class; the number below each pair of bars is its lower bound. The rise at 300 bases comes from mobile Alu elements.")));
    } else if cnv {
        o.push_str(&fig(k("c-profile"), fig_profile(rep, de), &[("vr", t("übliche Kopienzahl", "normal copy number")), ("va", t("abweichend um mehr als 0,5", "different by more than 0.5"))], t("Median je Million Basen, nach Bereinigung um den GC-Gehalt; Werte über 6 stehen bei 6. Einzelne farbige Punkte an Zentromeren und Chromosomenenden kommen von Wiederholungen. Eine Änderung über ein ganzes Chromosom oder einen Arm wäre als Reihe farbiger Punkte zu sehen. Bereiche unter etwa 500 000 Basen sind hier nicht sichtbar, sie stehen in der Tabelle.", "Median per million bases, corrected for the GC content; values above 6 are drawn at 6. Single coloured points at centromeres and chromosome ends come from repeats. A change of a whole chromosome or arm would be seen as a row of coloured points. Regions below about 500,000 bases are not visible here, they are in the table.")));
    } else {
    let many = list(&rep["contigs"]).len() > 1;
    if many {
        o.push_str(&fig(t("Lesetiefe je Chromosom", "Read depth per chromosome").into(), fig_depth(rep, de), &[], t("Mittlere Tiefe ohne Duplikate, Mapping-Qualität ab 30, auf X und Y ohne die pseudoautosomalen Bereiche. Bei XY liegen X und Y etwa bei der Hälfte der Autosomen, bei XX liegt Y nahe 0.", "Mean depth without duplicates, mapping quality 30 or more, on X and Y without the pseudoautosomal regions. With XY, X and Y are at about half of the autosomes; with XX, Y is near 0.")));
    }
    o.push_str(&fig(k("c-lengths"), fig_lengths(rep, de), &[("vr", t("Deletion", "deletion")), ("va", t("Insertion", "insertion"))], t("Zahl der Indels je Länge bis 30 Basen; längere stehen in PREFIX.json (bis 50 einzeln). Kurze Indels sind am häufigsten; Spitzen bei 4, 8, 12 Basen kommen von Wiederholungen aus vier Basen.", "Number of indels per length up to 30 bases; longer ones are in PREFIX.json (to 50 one by one). Short indels are the most frequent; peaks at 4, 8, 12 bases come from repeats of four bases.")));
    o.push_str(&fig(k("c-af"), fig_af(rep, de), &[], t("Bei einer heterozygoten Variante trägt etwa die Hälfte der Reads sie. Eine zweite Spitze bei niedrigen Werten spräche für Fremd-DNA oder viele Fehlrufe.", "About half of the reads carry a heterozygous variant. A second peak at low values would point to foreign DNA or many false calls.")));
    }
    for x in list(&part["results"]).iter().filter(|x| x["kind"] == "table") {
        let head: Vec<String> = list(&x["columns"]).iter().map(&r).collect();
        let rows: Vec<Vec<String>> = list(&x["rows"]).iter().map(|row| list(row).iter().map(&cell).collect()).collect();
        o.push_str(&format!("<h2>{}</h2>\n{}", r(&x["title"]), grid(&head, &rows)));
    }
    let ul = |title: String, items: Vec<String>| format!("<h2>{title}</h2>\n<div class=\"panel prose\"><ul>{}</ul></div>\n", items.iter().map(|x| format!("<li>{x}</li>")).collect::<String>());
    o.push_str(&ul(k("sec-meaning"), list(&part["meaning"]).iter().map(&r).collect()));
    o.push_str(&format!("<h2>{}</h2>\n<div class=\"panel\"><table>", k("sec-quality")));
    for q in list(&part["quality"]["items"]) {
        let mark = match q["ok"].as_bool() {
            Some(true) => "<span class=\"ok\">✓</span>",
            Some(false) => "<span class=\"warn\">!</span>",
            None => "",
        };
        o.push_str(&format!("<tr><td style=\"width:2em\">{mark}</td><td>{}</td><td class=\"n\">{}</td><td class=\"note\">{}</td></tr>", r(&q["label"]), esc(&val(&q["value"])), r(&q["requirement"])));
    }
    o.push_str("</table></div>\n");
    o.push_str(&format!("<h2>{}</h2>\n<div class=\"panel prose\"><p>{}</p><p>{}</p></div>\n", k("sec-method"), r(&part["method"]["text"]), r(&part["method"]["paper"]["text"])));
    o.push_str(&ul(k("sec-validation"), list(&part["validation"]).iter().map(|v| r(&v["text"])).collect()));
    let mut lim: Vec<String> = list(&part["limits"]).iter().map(|l| r(&l["text"])).collect();
    lim.push(r(&h["notice"]));
    o.push_str(&ul(k("sec-limits"), lim));
    o.push_str(&ul(
        k("sec-references"),
        list(&part["references"])
            .iter()
            .map(|x| {
                let link = x["doi"].as_str().map(|d| format!("https://doi.org/{d}")).unwrap_or_else(|| val(&x["url"]));
                format!("{} <a href=\"{1}\">{1}</a>", esc(&val(&x["apa"])), esc(&link))
            })
            .collect(),
    ));
    o.push_str("</section>\n");
    o.push_str(&details_tab(rep, log, de));
    o.push_str(&format!(
        "<footer><p>call-wgs {} · Peter Jungwirth, PJ Labs, ORCID <a href=\"https://orcid.org/{ORCID}\">{ORCID}</a> · <a href=\"{REPO}\">{REPO}</a> · {} {} · crc32 {}</p></footer>\n",
        esc(&val(&rep["version"])),
        t("Ergebnisdatei", "Result file"),
        esc(&val(&h["result"]["file"])),
        esc(&val(&h["result"]["crc32"]))
    ));
    o
}

/// the tab "Details": the measurements behind the result, the decisions of the run and its parameters
fn details_tab(rep: &Value, log: &[Value], de: bool) -> String {
    let t = |d: &'static str, e: &'static str| if de { d } else { e };
    let n = |v: &Value| v.as_u64().map(thousands).unwrap_or_else(|| val(v));
    let table = |head: &[&str], rows: Vec<Vec<String>>| grid(&head.iter().map(|h| h.to_string()).collect::<Vec<_>>(), &rows);
    let mut o = String::from("<section class=\"tab-d\">\n");
    if rep["schema"] == crate::sv::SCHEMA {
        o.push_str(&format!("<h2>{}</h2>\n", t("Zählung", "Counts")));
        let row = |d: &'static str, e: &'static str, v: &Value| vec![t(d, e).to_string(), n(v)];
        o.push_str(&table(
            &[t("Größe", "Quantity"), t("Wert", "Value")],
            vec![
                row("untersuchte Bruchpunkte", "breakpoints looked at", &rep["breakpoints"]),
                row("zusammengesetzte Kandidaten", "assembled candidates", &rep["candidates"]),
                row("Datensätze in der VCF", "records in the VCF", &rep["records"]),
                row("davon PASS", "of them PASS", &rep["pass"]),
                row("davon verworfen", "of them rejected", &rep["filtered"]),
                row("Schwelle der Wahrscheinlichkeit", "threshold of the probability", &rep["threshold"]),
                row("Fragmentlänge (Median)", "fragment length (median)", &rep["library"]["median"]),
                row("Streuung der Fragmentlänge", "spread of the fragment length", &rep["library"]["sd"]),
            ],
        ));
        let from = |i: usize| rep["size_from"][i].as_u64().unwrap_or(0);
        let k = rep["size_from"].as_array().map_or(0, |a| a.len());
        o.push_str(&format!("<h2>{}</h2>\n", t("Länge und Art", "Length and kind")));
        o.push_str(&table(
            &[t("Länge", "Length"), t("Deletion", "Deletion"), "Insertion", t("Duplikation", "Duplication"), "Inversion"],
            (0..k).map(|i| {
                let mut r = vec![if i + 1 < k { format!("{}–{}", thousands(from(i)), thousands(from(i + 1) - 1)) } else { format!("≥ {}", thousands(from(i))) }];
                r.extend(crate::svreport::KINDS.iter().map(|x| n(&rep[x]["sizes"][i])));
                r
            }).collect(),
        ));
    } else if rep["schema"] == crate::cnv::SCHEMA {
        o.push_str(&format!("<h2>{}</h2>\n", t("Zählung", "Counts")));
        let row = |d: &'static str, e: &'static str, v: &Value| vec![t(d, e).to_string(), n(v)];
        o.push_str(&table(
            &[t("Größe", "Quantity"), t("Wert", "Value")],
            vec![
                row("gezählte Reads", "reads counted", &rep["reads"]),
                row("Basen je Abschnitt", "bases per bin", &rep["bin"]),
                row("Reads je Abschnitt bei zwei Kopien", "reads per bin at two copies", &rep["reads_per_bin"]),
                row("Streuung eines Abschnitts", "spread of a bin", &rep["noise"]),
                row("Datensätze in der VCF", "records in the VCF", &rep["records"]),
                row("davon PASS", "of them PASS", &rep["pass"]),
                row("davon verworfen", "of them rejected", &rep["filtered"]),
                row("Kopien X, gemessen", "copies of X, measured", &rep["copies_x"]),
                row("Kopien Y, gemessen", "copies of Y, measured", &rep["copies_y"]),
            ],
        ));
        let from = |i: usize| rep["size_from"][i].as_u64().unwrap_or(0);
        let k = rep["size_from"].as_array().map_or(0, |a| a.len());
        o.push_str(&format!("<h2>{}</h2>\n", t("Länge und Art", "Length and kind")));
        o.push_str(&table(
            &[t("Länge", "Length"), t("Deletion", "Deletion"), t("Duplikation", "Duplication")],
            (0..k).map(|i| {
                let mut r = vec![if i + 1 < k { format!("{}–{}", thousands(from(i)), thousands(from(i + 1) - 1)) } else { format!("≥ {}", thousands(from(i))) }];
                r.extend(crate::cnvreport::KINDS.iter().map(|x| n(&rep[x]["sizes"][i])));
                r
            }).collect(),
        ));
    } else {
    o.push_str(&format!("<h2>{}</h2>\n<div class=\"panel fig\">{}<p class=\"note\">{}</p></div>\n", t("Genotyp-Qualität", "Genotype quality"), fig_gq(rep, de), t("Phred-Wert der Wahrscheinlichkeit, dass der Genotyp falsch ist: 20 heißt 1 %, 30 heißt 0,1 %.", "Phred value of the probability that the genotype is wrong: 20 means 1 %, 30 means 0.1 %.")));
    o.push_str(&format!("<h2>{}</h2>\n", t("Zählung", "Counts")));
    let row = |d: &'static str, e: &'static str, v: &Value| vec![t(d, e).to_string(), n(v)];
    o.push_str(&table(
        &[t("Größe", "Quantity"), t("Wert", "Value")],
        vec![
            row("Datensätze in der VCF", "records in the VCF", &rep["records"]),
            row("davon PASS", "of them PASS", &rep["pass"]),
            row("davon verworfen", "of them rejected", &rep["filtered"]),
            row("SNVs mit Kennzeichen UNSURE", "SNVs with the flag UNSURE", &rep["unsure"]["snv"]),
            row("andere mit Kennzeichen UNSURE", "others with the flag UNSURE", &rep["unsure"]["indel"]),
            row("Basen mit zu wenigen Reads", "bases with too few reads", &rep["low_depth"]["bases"]),
            row("Stellen mit zwei verschiedenen Varianten", "sites with two different variants", &rep["multiallelic"]),
            row("Transitionen", "transitions", &rep["ts"]),
            row("Transversionen", "transversions", &rep["tv"]),
            row("het/hom der Indels", "het/hom of the indels", &rep["indel_het_hom"]),
            row("Tiefe X / Autosomen", "depth X / autosomes", &rep["sex"]["x_ratio"]),
            row("Tiefe Y / Autosomen", "depth Y / autosomes", &rep["sex"]["y_ratio"]),
        ],
    ));
    o.push_str(&format!("<h2>{}</h2>\n", t("Chromosomen", "Chromosomes")));
    o.push_str(&table(
        &[t("Chromosom", "Chromosome"), t("Basen", "Bases"), t("ohne N", "without N"), "Reads", t("Tiefe", "Depth"), t("SNV je Mb", "SNV per Mb")],
        rep["contigs"].as_array().into_iter().flatten().map(|c| vec![esc(&val(&c["contig"])), n(&c["bases"]), n(&c["callable"]), n(&c["reads"]), val(&c["depth"]), if num(&c["callable"]) > 0.0 { format!("{:.0}", num(&c["snv"]) * 1e6 / num(&c["callable"])) } else { "-".into() }]).collect(),
    ));
    }
    let decisions: Vec<&Value> = log.iter().filter(|e| e["kind"] == "decision").collect();
    if !decisions.is_empty() {
        o.push_str(&format!("<h2>{}</h2>\n<div class=\"panel prose\">", t("Entscheidungen des Programms", "Decisions of the program")));
        if de {
            o.push_str("<p>Aus dem Protokoll PREFIX.log.jsonl, im Wortlaut (Englisch).</p>");
        }
        o.push_str("<ul>");
        for d in decisions {
            o.push_str(&format!("<li><b>{} · {}</b>: {} <span class=\"note\">({}) {}</span></li>", esc(&val(&d["step"])), esc(&val(&d["subject"])), esc(&val(&d["decision"])), esc(&val(&d["reason"])), esc(&d["values"].as_object().into_iter().flatten().map(|(k, v)| format!("{k} {}", n(v))).collect::<Vec<_>>().join(", "))));
        }
        o.push_str("</ul></div>\n");
    }
    if let Some(hd) = log.iter().find(|e| e["kind"] == "header") {
        o.push_str(&format!("<h2>{}</h2>\n", t("Parameter des Laufs", "Parameters of the run")));
        let mut rows: Vec<Vec<String>> = vec![];
        for (k, v) in hd["parameters"].as_object().into_iter().flatten() {
            rows.push(vec![esc(k), esc(&if v.is_string() { val(v) } else { v.to_string() })]);
        }
        let set = hd["environment_set"].as_object();
        for (k, v) in hd["defaults"].as_object().into_iter().flatten().filter(|(k, _)| !set.is_some_and(|s| s.contains_key(*k))) {
            rows.push(vec![esc(k), esc(&val(v))]);
        }
        for (k, v) in set.into_iter().flatten() {
            rows.push(vec![format!("{} ({})", esc(k), t("gesetzt", "set")), esc(&val(v))]);
        }
        rows.push(vec![t("Befehl", "command").into(), esc(&hd["command"].as_array().into_iter().flatten().map(val).collect::<Vec<_>>().join(" "))]);
        o.push_str(&table(&[t("Parameter", "Parameter"), t("Wert", "Value")], rows));
    }
    o.push_str("</section>\n");
    o
}

/// a table in a panel. A column is set right, head and cells alike, when all its cells are numbers
/// (or a mark or "-"); otherwise left, so that head and values of a column always line up.
fn grid(head: &[String], rows: &[Vec<String>]) -> String {
    let numeric = |c: &str| {
        let c = c.trim();
        matches!(c, "-" | "✓" | "✗" | "") || (c.trim_start_matches('-').starts_with(|ch: char| ch.is_ascii_digit()) && c.chars().all(|ch| ch.is_ascii_digit() || " \u{202f}.,/()-–".contains(ch)))
    };
    let right: Vec<bool> = (0..head.len()).map(|i| i > 0 && rows.iter().any(|r| r.get(i).is_some_and(|c| c.starts_with(|ch: char| ch.is_ascii_digit() || ch == '-'))) && rows.iter().all(|r| r.get(i).is_none_or(|c| numeric(c)))).collect();
    let mut o = String::from("<div class=\"panel\"><table><thead><tr>");
    for (i, h) in head.iter().enumerate() {
        o.push_str(&format!("<th{}>{h}</th>", if right[i] { " class=\"n\"" } else { "" }));
    }
    o.push_str("</tr></thead><tbody>");
    for r in rows {
        o.push_str("<tr>");
        for (i, c) in r.iter().enumerate() {
            o.push_str(&format!("<td class=\"{}\">{c}</td>", if i == 0 { "g" } else if right.get(i) == Some(&true) { "n" } else { "" }));
        }
        o.push_str("</tr>");
    }
    o.push_str("</tbody></table></div>\n");
    o
}

/// the page from the result and its report part; first language from `CALL_WGS_LANG` (de/en) or `LANG`
pub fn render(rep: &Value, part: &Value, log: &[Value]) -> String {
    let lang = std::env::var("CALL_WGS_LANG").or_else(|_| std::env::var("LANG")).unwrap_or_default().to_ascii_lowercase();
    let first = if lang.starts_with("de") { "de" } else { "en" };
    let css = CSS.replace("F400", &b64(FONT400)).replace("F500", &b64(FONT500)) + EXTRA_CSS;
    let sample = esc(part["head"]["sample"].as_str().unwrap_or(""));
    let crc = esc(&part["head"]["result"]["crc32"].as_str().unwrap_or("").to_uppercase());
    let mut o = format!(
        "<!DOCTYPE html>\n<html lang=\"{first}\"><head><meta charset=\"utf-8\"><meta name=\"viewport\" content=\"width=device-width,initial-scale=1\">\n<title>call-wgs · {sample}</title>\n<style>{css}\n@page{{@bottom-left{{content:'{sample} · {}-{crc} · call-wgs · RUO'}}}}</style></head><body>\n<input class=\"sw\" type=\"radio\" name=\"lang\" id=\"L-de\" aria-label=\"Deutsch\"{}><input class=\"sw\" type=\"radio\" name=\"lang\" id=\"L-en\" aria-label=\"English\"{}><input class=\"sw\" type=\"radio\" name=\"tab\" id=\"T-r\" aria-label=\"Ergebnis / Result\" checked><input class=\"sw\" type=\"radio\" name=\"tab\" id=\"T-d\" aria-label=\"Details\">\n<header class=\"bar\"><div class=\"bar-in\"><div class=\"brand\">PJ Labs <i>·</i> call-wgs</div><nav class=\"seg lang\"><label for=\"L-de\">Deutsch</label><label for=\"L-en\">English</label></nav></div></header>\n",
        number(rep),
        if first == "de" { " checked" } else { "" },
        if first == "en" { " checked" } else { "" }
    );
    o.push_str(&format!("<main lang=\"de\" class=\"l-de\">\n{}</main>\n<main lang=\"en\" class=\"l-en\">\n{}</main>\n", one(rep, part, log, true), one(rep, part, log, false)));
    o.push_str("<script>");
    o.push_str(JS);
    o.push_str("</script></body></html>\n");
    o
}

const EXTRA_CSS: &str = "
svg .vr{fill:var(--soft-fg)}svg .va{fill:var(--acc)}svg .axl{stroke:var(--soft-fg);stroke-width:1}
.keys i.vr{background:var(--soft-fg);border-color:var(--soft-fg)}.keys i.va{background:var(--acc);border-color:var(--acc)}
";

/// write PREFIX.html (and PREFIX.report.json, which it is built from) from PREFIX.json
pub fn write(prefix: &str) -> Result<(), String> {
    let (_, rep) = crate::report::load(prefix)?;
    crate::report::write(prefix)?;
    let part: Value = serde_json::from_str(&std::fs::read_to_string(format!("{prefix}.report.json")).map_err(|e| e.to_string())?).map_err(|e| e.to_string())?;
    let log: Vec<Value> = std::fs::read_to_string(format!("{prefix}.log.jsonl")).map(|t| t.lines().filter_map(|l| serde_json::from_str(l).ok()).collect()).unwrap_or_default();
    let out = format!("{prefix}.html");
    std::fs::write(&out, render(&rep, &part, &log)).map_err(|e| format!("{out}: {e}"))
}

/// `call-wgs html PREFIX.json`: the page again, e.g. after an update of the program
pub fn run(a: &[String]) {
    let Some(j) = a.first() else { crate::errors::fail("CW-E001", "usage: call-wgs html PREFIX.json") };
    let prefix = j.strip_suffix(".json").unwrap_or(j);
    if !std::path::Path::new(&format!("{prefix}.json")).is_file() {
        crate::errors::fail("CW-E021", &format!("{prefix}.json not found"));
    }
    write(prefix).unwrap_or_else(|e| if e.contains(".json") { crate::errors::fail("CW-E021", &e) } else { crate::errors::fail("CW-E020", &e) });
    eprintln!("[html] wrote {prefix}.html");
}

#[cfg(test)]
mod tests {
    #[test]
    fn axis_ends_are_round() {
        assert_eq!(super::axis_top(47.0), 50.0);
        assert_eq!(super::axis_top(91.0), 100.0);
        assert_eq!(super::ticks(50.0), vec![0.0, 20.0, 40.0]);
    }
}
