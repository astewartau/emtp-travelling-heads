const { chromium } = require('playwright');
(async () => {
  const b = await chromium.launch();
  const ctx = await b.newContext({viewport:{width:1440,height:1000}, colorScheme:'light', deviceScaleFactor:2});
  await ctx.addInitScript(() => { try { localStorage.setItem('qsmci-theme','light'); } catch(e){} });
  const p = await ctx.newPage();
  await p.goto('https://qsmxt.github.io/QSM-CI/results.html', {waitUntil:'networkidle', timeout:90000});
  await p.waitForTimeout(2000);
  await p.getByText('Harmonization (2026)', {exact:true}).first().click();
  await p.waitForTimeout(3000);
  await p.getByText('Pipeline reproducibility', {exact:true}).first().click();
  await p.waitForTimeout(8000);
  await p.screenshot({path:'qsmci_shots/pipe_tab.png', fullPage:true});
  console.log('done'); await b.close(); })();
