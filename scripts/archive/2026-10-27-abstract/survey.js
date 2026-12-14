const { chromium } = require('playwright');
(async () => {
  const b = await chromium.launch();
  const ctx = await b.newContext({viewport:{width:1440,height:900}, colorScheme:'light', deviceScaleFactor:1});
  const p = await ctx.newPage();
  for (const pg of ['index.html','leaderboard.html','results.html','data.html','findings.html']) {
    try { await p.goto('https://qsmxt.github.io/QSM-CI/'+pg, {waitUntil:'networkidle', timeout:60000}); await p.waitForTimeout(3000);
      await p.screenshot({path:`qsmci_shots/survey_${pg}.png`}); console.log('ok', pg, await p.title()); } catch(e) { console.log('fail', pg, e.message.slice(0,100)); }
  }
  await b.close(); })();
