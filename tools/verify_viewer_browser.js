// Run through playwright-cli run-code --filename tools/verify_viewer_browser.js.
// Serve target/platform-increment/viewer.html at http://127.0.0.1:8765 first.
async (page) => {
  const errors = [], external = [];
  page.on('pageerror', e => errors.push(String(e)));
  await page.route('**/*', route => {
    const url = route.request().url();
    if (url.startsWith('http://127.0.0.1:8765/') || url.startsWith('data:') || url.startsWith('blob:')) return route.continue();
    external.push(url); return route.abort();
  });
  await page.setViewportSize({width: 1280, height: 1000});
  await page.goto('http://127.0.0.1:8765/viewer.html', {waitUntil: 'networkidle'});
  await page.locator('#ui-language').selectOption('ru');
  if (await page.locator('h1').innerText() !== 'Структура молекулы и спектры') throw Error('Russian language switch failed');
  await page.locator('#ui-language').selectOption('en');
  if (await page.locator('h1').innerText() !== 'Molecular structure and spectra') throw Error('English language switch failed');
  if (await page.locator('.js-plotly-plot').count() !== 3) throw Error('Three spectra were not rendered');
  if (await page.locator('#molecule3d canvas').count() !== 1) throw Error('3D canvas missing');
  await page.locator('#style3d').selectOption('sphere');
  const sphere = await page.evaluate(() => !!viewer.getModel().selectedAtoms({})[0].style.sphere);
  if (!sphere) throw Error('3D style did not change');
  const before = await page.evaluate(() => viewer.getView());
  const canvas = await page.locator('#molecule3d canvas').boundingBox();
  await page.mouse.move(canvas.x + canvas.width/2, canvas.y + canvas.height/2);
  await page.mouse.down(); await page.mouse.move(canvas.x + canvas.width/2+80, canvas.y+canvas.height/2+50, {steps: 10}); await page.mouse.up();
  const after = await page.evaluate(() => viewer.getView());
  if (JSON.stringify(before) === JSON.stringify(after)) throw Error('3D rotation did not change view');
  const pane = await page.locator('#depiction').boundingBox();
  await page.mouse.move(pane.x+pane.width/2, pane.y+pane.height/2); await page.mouse.wheel(0,-200);
  await page.waitForFunction(() => document.querySelector('#depiction svg').style.transform.includes('scale(1.1)'));
  await page.getByRole('button', {name:'Reset 2D',exact:true}).click();
  const span = await page.evaluate(() => {const r=document.getElementById('spectrum-0')._fullLayout.xaxis.range;return Math.abs(r[1]-r[0]);});
  await page.locator('#spectrum-0').getByRole('button',{name:'Zoom in',exact:true}).click();
  await page.waitForFunction(old => {const r=document.getElementById('spectrum-0')._fullLayout.xaxis.range;return Math.abs(r[1]-r[0])<old;}, span);
  await page.screenshot({path:'target/platform-increment/viewer-desktop.png',fullPage:true});
  await page.setViewportSize({width:390,height:844});
  await page.waitForTimeout(300);
  const fits = await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth+1);
  if (!fits) throw Error('Mobile layout overflows');
  await page.screenshot({path:'target/platform-increment/viewer-mobile.png',fullPage:true});
  if(errors.length || external.length) throw Error(JSON.stringify({errors,external}));
  const result={passed:true,plots:3,language_switch_ru_en:true,structure_2d_zoom:true,structure_3d_style:true,structure_3d_rotation:true,spectrum_zoom:true,mobile_fits:true,page_errors:errors,external_requests:external};
  return result;
}
