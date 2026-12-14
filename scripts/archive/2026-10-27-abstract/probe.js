const { chromium } = require('playwright');
(async () => {
  const b = await chromium.launch(); const ctx = await b.newContext({viewport:{width:1440,height:1000}});
  await ctx.addInitScript(() => { try { localStorage.setItem('qsmci-theme','light'); } catch(e){} });
  const p = await ctx.newPage();
  await p.goto('https://qsmxt.github.io/QSM-CI/results.html', {waitUntil:'networkidle', timeout:90000});
  await p.getByText('Harmonization (2026)', {exact:true}).first().click(); await p.waitForTimeout(3000);
  await p.getByText('Pipeline reproducibility', {exact:true}).first().click(); await p.waitForTimeout(6000);
  const info = await p.evaluate(() => {
    const t = [...document.querySelectorAll('*')].find(e => e.children.length === 0 && e.textContent.trim() === 'WH-QSM (QSM.rs)');
    let chain = []; let e = t; for (let i = 0; i < 6 && e; i++) { chain.push(e.tagName + '.' + (e.className || '').toString().slice(0, 90) + ' kids=' + e.children.length); e = e.parentElement; }
    const cell = [...document.querySelectorAll('*')].find(e => e.children.length === 0 && e.textContent.trim() === '3.6%');
    let c2 = []; e = cell; for (let i = 0; i < 4 && e; i++) { c2.push(e.tagName + '.' + (e.className || '').toString().slice(0, 90) + ' title=' + (e.getAttribute('title') || '').slice(0, 80)); e = e.parentElement; }
    const hdr = [...document.querySelectorAll('*')].filter(e => e.children.length === 0 && /^SHARP \(/.test(e.textContent.trim())).map(e => e.tagName + ' title=' + e.getAttribute('title') + ' parent=' + e.parentElement.className.slice(0, 60));
    return {chain, c2, hdr};
  });
  console.log(JSON.stringify(info, null, 1)); await b.close(); })();
