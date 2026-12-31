const { chromium } = require('playwright');
(async () => {
  const b = await chromium.launch();
  const p = await b.newPage({ viewport:{width:1280,height:900}, deviceScaleFactor:2 });
  const errs=[], fails=[];
  p.on('console', m => { if(m.type()==='error') errs.push(m.text()); });
  p.on('pageerror', e => errs.push('PAGEERROR: '+e.message));
  p.on('requestfailed', r => fails.push(r.url()+' :: '+r.failure()?.errorText));
  const resp = await p.goto('https://billshipman-personal.github.io/conjecture-cost-explorer/',
                            { waitUntil:'networkidle', timeout:60000 });
  await p.waitForTimeout(1500);
  console.log('HTTP', resp.status());
  const stats = await p.evaluate(() => ({
    tiles: document.querySelectorAll('.tile').length,
    bars:  document.querySelectorAll('.bar').length,
    rows:  document.querySelectorAll('#tbl tbody tr').length,
    count: document.getElementById('count')?.textContent,
    warn:  document.getElementById('warn')?.hidden ? null
             : document.getElementById('warn')?.textContent.trim().slice(0,90),
  }));
  console.log('rendered:', JSON.stringify(stats));
  console.log('console errors:', errs.length? errs.join(' | ') : 'none');
  console.log('failed requests:', fails.length? fails.join(' | ') : 'none');
  await p.screenshot({ path:'live.png' });
  await b.close();
})();
