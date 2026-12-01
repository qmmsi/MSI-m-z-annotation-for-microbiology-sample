// Browser smoke test for index.html.  Run:  npm install playwright && npx playwright install chromium && node tests/smoke.js
// Serves the repository folder on a local port, opens the page in headless Chromium and checks the main flows.
const http = require('http'), fs = require('fs'), path = require('path');
const { chromium } = require('playwright');

const ROOT = path.join(__dirname, '..');
const TYPES = { '.html': 'text/html; charset=utf-8', '.json': 'application/json', '.js': 'text/javascript', '.css': 'text/css' };
const server = http.createServer((req, res) => {
  const f = path.join(ROOT, decodeURIComponent(req.url.split('?')[0]).replace(/^\/+/, '') || 'index.html');
  if (!f.startsWith(ROOT) || !fs.existsSync(f) || fs.statSync(f).isDirectory()) { res.writeHead(404); return res.end(); }
  res.writeHead(200, { 'Content-Type': TYPES[path.extname(f)] || 'application/octet-stream' });
  fs.createReadStream(f).pipe(res);
});

let failed = 0;
function check(name, ok, info) { console.log((ok ? 'ok   ' : 'FAIL ') + name + (ok || info === undefined ? '' : '  -> ' + JSON.stringify(info))); if (!ok) failed++; }
const near = (a, b, d) => Math.abs(a - b) <= d;

(async () => {
  await new Promise(r => server.listen(0, r));
  const url = 'http://127.0.0.1:' + server.address().port + '/index.html';
  const browser = await chromium.launch();
  const page = await browser.newPage({ viewport: { width: 1400, height: 900 } });
  const errors = [];
  page.on('pageerror', e => errors.push(e.message));
  page.on('dialog', d => d.dismiss());
  await page.goto(url);

  // 1. layout: every sidebar card is a direct child of .side, and .main is not inside the sidebar
  const layout = await page.evaluate(() => ({
    cards: [...document.querySelector('.side').children].filter(e => e.classList.contains('card')).length,
    mainInSide: !!document.querySelector('.side .main'),
    mainLeft: document.querySelector('.main').getBoundingClientRect().left,
  }));
  check('layout: sidebar cards', layout.cards >= 6, layout);
  check('layout: results panel beside the sidebar', !layout.mainInSide && layout.mainLeft > 200, layout);

  // 2. isotope maths against textbook values
  const iso = await page.evaluate(() => {
    const unit = { t: 'unit', R: 0 };
    const rel = (f, k) => isoPattern(formulaComp(f), 0, 1, unit).filter(e => e.k === k).reduce((s, e) => s + e.rel, 0) * 100;
    // fine structure: methionine [M+H]+ at R 120k (Orbitrap) splits M+2 into 34S and 13C2/18O
    const met = isoPattern(formulaComp('C5H12NO2S'), 150.0583, 1, { t: 'orbitrap', R: 120000 }).filter(e => e.k === 2 && e.rel > 0.001);
    return { c20m1: rel('C20H33O2', 1), c20m2: rel('C20H33O2', 2), glcCl: rel('C6H12O6Cl', 2), br: rel('C10H16BrN2', 2), metM2: met.length, metLab: met.map(e => e.lab) };
  });
  check('isotopes: C20H33O2 M+1 ≈ 22.1 %', near(iso.c20m1, 22.1, 0.3), iso);
  check('isotopes: C20H33O2 M+2 ≈ 2.7 %', near(iso.c20m2, 2.73, 0.1), iso);
  check('isotopes: C6H12O6Cl M+2 ≈ 33 %', near(iso.glcCl, 33.4, 0.5), iso);
  check('isotopes: Br compound M+2 ≈ 98 %', near(iso.br, 98, 2), iso);
  check('isotopes: 34S resolved from 13C2 at high resolution', iso.metM2 >= 2 && iso.metLab.some(l => /³⁴S/.test(l)), iso);

  // 3. plausibility rules
  const pl = await page.evaluate(() => {
    const H = ADDUCTS.find(a => a.id === 'M+H'), W = ADDUCTS.find(a => a.id === 'M+H-H2O');
    return { glc: plausibility('C6H12O6', H).length, choline: plausibility('C5H14NO', H).length, noO: plausibility('C6H6', W).length };
  });
  check('plausibility: glucose passes', pl.glc === 0, pl);
  check('plausibility: choline cation (half RDBE) flagged', pl.choline > 0, pl);
  check('plausibility: water loss without O flagged', pl.noO > 0, pl);

  // 4. full annotation run with intensities
  await page.click('[data-db="lmsd"]');
  await page.fill('#mzInput', '305.2475, 100000\n306.2509, 21500\n307.2542, 2600\n327.2295, 30000\n215.0328, 50000\n217.0299, 4000');
  await page.click('text=Run annotation');
  await page.waitForSelector('#resultTable tbody tr');
  const rows = await page.$$eval('#resultTable tbody tr', rs => rs.map(r => r.innerText.replace(/\s+/g, ' ')));
  const ara = rows.find(r => /C20H32O2 \[M\+H\]/.test(r)) || '';
  check('annotation: arachidonic-acid formula found as [M+H]+', !!ara, rows.slice(0, 5));
  check('annotation: [M+Na]+ seen on another peak supports [M+H]+', /also seen as \[M\+Na\]/.test(ara), ara);
  check('annotation: isomers grouped', /isomer/.test(ara), ara);
  const top = await page.evaluate(() => RESULTS.filter(r => r.formula === 'C20H32O2' && r.adId === 'M+H')[0]);
  check('score: well-supported hit scores ≥ 80', top && top.score >= 80, top && top.score);

  // 5. HTML in names is shown as text, never run
  await page.fill('#mName', '<img src=x onerror="window.__xss=1">');
  await page.fill('#mForm', 'C6H12O6');
  await page.click('text=+ Add metabolite');
  await page.click('text=Run annotation');
  await page.waitForTimeout(300);
  const xss = await page.evaluate(() => ({ ran: !!window.__xss, img: document.querySelectorAll('#resultTable img, #mineList img, #mMsg img').length }));
  check('escaping: names are not parsed as HTML', !xss.ran && xss.img === 0, xss);

  // 6. compare panel and CSV export
  await page.click('#resultTable tbody tr >> text=compare ›');
  await page.waitForTimeout(300); const icText = await page.innerText('#icOut');
  check('compare panel opens', /isotope pattern/i.test(icText), icText.slice(0, 200));
  const [dl] = await Promise.all([page.waitForEvent('download'), page.click('text=Export results (CSV)')]);
  const csv = fs.readFileSync(await dl.path(), 'utf8');
  check('CSV export has score and plausibility columns', /score/.test(csv.split('\n')[0]) && /plausibility/.test(csv.split('\n')[0]));

  // 7. uploaded database and resolution settings survive a reload
  const csvFile = path.join(require('os').tmpdir(), 'smoke_db.csv');
  fs.writeFileSync(csvFile, 'name,formula,id\nSmokeine,C9H11NO2,X1\n');
  await page.setInputFiles('#dbFile', csvFile);
  await page.waitForTimeout(300);
  await page.selectOption('#resType', 'tof'); await page.fill('#resR', '45000'); await page.dispatchEvent('#resR', 'change');
  await page.reload(); await page.waitForTimeout(800);
  const kept = await page.evaluate(() => ({ db: CUSTOM.map(c => c.label), t: document.getElementById('resType').value, R: document.getElementById('resR').value }));
  check('uploaded database kept after reload', kept.db.includes('smoke_db'), kept);
  check('resolution setting kept after reload', kept.t === 'tof' && kept.R === '45000', kept);
  check('page stays small (built-in databases load on demand)', fs.statSync(path.join(ROOT, 'index.html')).size < 500000);

  check('no JavaScript errors', errors.length === 0, errors);
  await browser.close(); server.close();
  console.log(failed ? `\n${failed} check(s) failed` : '\nall checks passed');
  process.exit(failed ? 1 : 0);
})().catch(e => { console.error(e); process.exit(1); });
