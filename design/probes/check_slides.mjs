// Render the delivered HTML offline and exercise Marp's presentation interface.
import fs from 'node:fs/promises';
import path from 'node:path';
import os from 'node:os';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { createRequire } from 'node:module';
const require = createRequire(import.meta.url);
const puppeteer = require('../slides/node_modules/puppeteer-core');
const design = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..');
const output = path.join(design, 'slides/.qa/kidscpp-native-reduction');
// After a full visual pass, recapture only edited slides while still checking
// bounds on every slide. Existing captures of unchanged slides remain valid.
const captureSlides = process.env.SLIDES
  ? new Set(process.env.SLIDES.split(',').map(Number)) : null;
const profile = await fs.mkdtemp(path.join(os.tmpdir(), 'kidscpp-slide-browser-'));
await fs.mkdir(output, { recursive: true });
const browser = await puppeteer.launch({
  executablePath: process.env.CHROME_PATH || '/Applications/Google Chrome.app/Contents/MacOS/Google Chrome',
  headless: true, userDataDir: profile,
  args: ['--no-first-run', '--no-default-browser-check', '--disable-background-networking']
});
const report = { slides: [], consoleErrors: [], externalRequests: [], interactions: {} };
try {
  const page = await browser.newPage();
  page.on('pageerror', error => report.consoleErrors.push(String(error)));
  page.on('console', message => { if(message.type() === 'error') report.consoleErrors.push(message.text()); });
  page.on('request', request => { if (/^https?:/.test(request.url())) report.externalRequests.push(request.url()); });
  await page.setOfflineMode(true);
  await page.setViewport({ width: 1280, height: 720, deviceScaleFactor: 1 });
  const url = pathToFileURL(path.join(design, 'kidscpp-native-reduction.html')).href;
  await page.goto(url + '#1', { waitUntil: 'load' });
  await page.evaluate(() => document.fonts.ready);
  const frame = async () => page.evaluate(() => new Promise(resolve => requestAnimationFrame(() => requestAnimationFrame(resolve))));
  const inspect = async (number, viewport) => {
    await page.evaluate(n => { location.hash = String(n); }, number);
    await frame();
    const capture = !captureSlides || captureSlides.has(number);
    if (capture) {
      // Let the built-in controls auto-hide before taking the content screenshot.
      await page.mouse.move(1, 1);
      await new Promise(resolve => setTimeout(resolve, 2600));
    }
    const bounds = await page.evaluate(n => {
      const slide = document.getElementById(String(n));
      const box = slide.getBoundingClientRect();
      const scale = box.width / 1280;
      const issues = [];
      for (const el of slide.querySelectorAll('h1,h2,h3,p,pre,table,li,.diagram')) {
        if (getComputedStyle(el).display === 'none') continue;
        const r = el.getBoundingClientRect();
        if (r.width && (r.right > box.right - 20*scale || r.left < box.left + 20*scale || r.bottom > box.bottom - 35*scale || r.top < box.top))
          issues.push({tag:el.tagName,text:el.textContent.slice(0,100),bottom:r.bottom-box.top,right:r.right-box.left});
        if (el.tagName === 'PRE' && el.scrollWidth > el.clientWidth+1)
          issues.push({tag:'PRE',text:'horizontal overflow',scrollWidth:el.scrollWidth,clientWidth:el.clientWidth});
      }
      return {title:slide.querySelector('h1').textContent, width:box.width,height:box.height,issues};
    }, number);
    if (capture) await page.screenshot({path:path.join(output,`${viewport}-${String(number).padStart(2,'0')}.png`)});
    report.slides.push({ number, viewport, captured: capture, ...bounds });
  };
  const count = await page.$$eval('section[id]', slides => slides.length);
  for (let n=1;n<=count;n++) await inspect(n,'desktop');
  await page.setViewport({ width: 1024, height: 768, deviceScaleFactor: 1 });
  for (let n=1;n<=count;n++) await inspect(n,'laptop');
  await page.setViewport({ width: 1280, height: 720, deviceScaleFactor: 1 });
  await page.evaluate(() => location.hash='1'); await frame();
  await page.keyboard.press('ArrowRight'); await frame();
  report.interactions.keyboard = await page.evaluate(() => location.hash === '#2');
  await page.click('.contents a[href="#5"]'); await frame();
  report.interactions.sectionJump = await page.evaluate(() => location.hash === '#5');
  await page.keyboard.press('o'); await frame();
  report.interactions.overview = await page.evaluate(() => {
    const overlay = document.querySelector('.bespoke-marp-overview');
    return {open:overlay?.dataset.open,visible:overlay?.dataset.open==='1' && getComputedStyle(overlay).visibility==='visible'};
  });
  await page.screenshot({path:path.join(output,'overview.png')});
  await page.keyboard.press('Escape'); await frame();
  const popupPromise = new Promise(resolve => page.once('popup', resolve));
  await page.keyboard.press('p');
  const popup = await Promise.race([popupPromise,new Promise(resolve => setTimeout(() => resolve(null),5000))]);
  if (popup) {
    await popup.waitForFunction(() => document.readyState === 'complete');
    report.interactions.presenter = {opened:true,url:popup.url(),view:await popup.$eval('body', e=>e.dataset.bespokeView)};
    await popup.screenshot({path:path.join(output,'presenter.png')});
  } else report.interactions.presenter = {opened:false};
  await page.goto(url+'#11', {waitUntil:'load'}); await frame();
  report.interactions.deepLink = await page.evaluate(()=>location.hash==='#11' && document.getElementById('11').getBoundingClientRect().width>0);
  report.offline = true;
  await fs.writeFile(path.join(output,'browser-check.json'),JSON.stringify(report,null,2)+'\n');
  console.log(JSON.stringify({count,overflow:report.slides.filter(s=>s.issues.length),errors:report.consoleErrors,externalRequests:report.externalRequests,interactions:report.interactions},null,2));
} finally {
  await browser.close();
  await fs.rm(profile,{recursive:true,force:true});
}
