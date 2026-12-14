const { chromium } = require('playwright');
(async () => {
  const b = await chromium.launch();
  const ctx = await b.newContext({viewport:{width:1440,height:1000}, colorScheme:'light', deviceScaleFactor:2});
  await ctx.addInitScript(() => { try { localStorage.setItem('qsmci-theme','light'); } catch(e){} });
  const p = await ctx.newPage();
  // 1: results page, Harmonization tab
  await p.goto('https://qsmxt.github.io/QSM-CI/results.html', {waitUntil:'networkidle', timeout:90000});
  await p.waitForTimeout(2000);
  await p.getByText('Harmonization (2026)', {exact:true}).first().click();
  await p.waitForTimeout(6000);
  await p.screenshot({path:'qsmci_shots/harm_tab.png', fullPage:true});
  // 2: viewer deep link
  const url = 'https://qsmxt.github.io/QSM-CI/submission.html?pipeline=romeo-qsmrs%2Bpdf-qsmrs%2Bwhqsm-qsmrs&dataset=repro&acq=s005002-site1-achieva-bridge-run1';
  await p.goto(url, {waitUntil:'networkidle', timeout:120000});
  await p.waitForTimeout(12000);
  await p.screenshot({path:'qsmci_shots/viewer.png', fullPage:true});
  console.log('done'); await b.close(); })();
