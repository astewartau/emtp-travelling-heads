const { chromium } = require('playwright');
(async () => {
  const b = await chromium.launch();
  const ctx = await b.newContext({viewport:{width:1440,height:1000}, colorScheme:'light', deviceScaleFactor:2.5});
  await ctx.addInitScript(() => { try { localStorage.setItem('qsmci-theme','light'); } catch(e){} });
  const p = await ctx.newPage();
  await p.goto('https://qsmxt.github.io/QSM-CI/results.html', {waitUntil:'networkidle', timeout:90000});
  await p.waitForTimeout(2000);
  await p.getByText('Harmonization (2026)', {exact:true}).first().click(); await p.waitForTimeout(3000);
  await p.getByText('Pipeline reproducibility', {exact:true}).first().click(); await p.waitForTimeout(6000);
  // switch field mapping to ROMEO
  const sels = p.locator('select');
  const n = await sels.count(); let done = false;
  for (let i = 0; i < n && !done; i++) {
    const opts = await sels.nth(i).locator('option').allTextContents();
    const o = opts.find(t => /ROMEO/.test(t));
    if (o && await sels.nth(i).isVisible()) { await sels.nth(i).selectOption({label: o}); done = true; }
  }
  console.log('romeo selected', done);
  await p.addStyleTag({content: 'header, nav, .sticky, [class*="sticky"], [class*="fixed"] {position: static !important}'});
  await p.waitForTimeout(4000);
  const card = p.getByText('Combination matrix', {exact:true}).first().locator('xpath=ancestor::div[contains(@class,"rounded")][1]');
  await card.screenshot({path:'qsmci_shots/matrix_romeo.png'});
  // viewer page
  await p.goto('https://qsmxt.github.io/QSM-CI/submission.html?pipeline=romeo-qsmrs%2Bpdf-qsmrs%2Bwhqsm-qsmrs&dataset=repro&acq=s005002-site1-achieva-bridge-run1', {waitUntil:'networkidle', timeout:120000});
  await p.waitForTimeout(10000);
  const ax = p.getByRole('button', {name:'Axial', exact:true}).first();
  if (await ax.count()) { await ax.click(); await p.waitForTimeout(4000); }
  await p.addStyleTag({content: 'header, nav, .sticky, [class*="sticky"], [class*="fixed"] {position: static !important}'});
  await p.waitForTimeout(500);
  const r = await p.evaluate(() => {
    const rect = (e) => { const b = e.getBoundingClientRect(); return {x: b.x + scrollX, y: b.y + scrollY, w: b.width, h: b.height}; };
    const byText = (t) => [...document.querySelectorAll('h1,h2,h3,h4,div,span,button')].find(e => e.textContent.trim() === t && e.children.length === 0);
    const up = (e) => { while (e && !(getComputedStyle(e).borderTopWidth !== '0px' && e.getBoundingClientRect().width > 250)) e = e.parentElement; return e; };
    const m = up(byText('Metrics')); const mag = byText('Magnitude');
    const harm = [...document.querySelectorAll('button')].filter(e => e.textContent.trim() === 'Harmonization (2026)').pop();
    return {m: rect(m), mag: rect(up(mag)), harm: rect(harm)};
  });
  const mbox = {x: r.m.x, y: r.m.y, width: r.m.w, height: r.m.h}, magbox = {x: r.mag.x, y: r.mag.y}, tbox = {x: r.harm.x, y: r.harm.y};
  console.log(JSON.stringify({mbox, magbox, tbox}));
  const x0 = Math.min(magbox.x, tbox.x) - 30, y0 = tbox.y - 14, x1 = mbox.x + mbox.width + 6, y1 = mbox.y + mbox.height + 6;
  await p.screenshot({path:'qsmci_shots/viewer_crop.png', fullPage:true, clip:{x:x0, y:y0, width:x1-x0, height:y1-y0}});
  console.log('done'); await b.close(); })();
