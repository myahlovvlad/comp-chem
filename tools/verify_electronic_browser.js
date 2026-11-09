// playwright-cli run-code --filename tools/verify_electronic_browser.js
async (page) => {
  const errors=[], external=[];
  page.on('pageerror', e=>errors.push(String(e)));
  await page.route('**/*', route=>{
    const url=route.request().url();
    if(url.startsWith('http://127.0.0.1:8765/')||url.startsWith('data:')||url.startsWith('blob:'))return route.continue();
    external.push(url);return route.abort();
  });
  await page.setViewportSize({width:1280,height:1000});
  await page.goto('http://127.0.0.1:8765/target/excited-workflow/electronic.html',{waitUntil:'networkidle'});
  if(await page.locator('#electronic3d canvas').count()!==1)throw Error('Missing electronic field canvas');
  if(await page.locator('#field-choice option').count()!==3)throw Error('Missing density/HOMO/LUMO');
  await page.locator('#field-choice').selectOption('2');
  await page.locator('#field-iso').fill('0.04');await page.locator('#field-iso').dispatchEvent('change');
  const phase=await page.evaluate(()=>{const f=fields[2];return {positive:f.cube.includes('e-'),orbital:f.orbital,selected:fieldChoice.value};});
  if(!phase.orbital||phase.selected!=='2')throw Error('MO selector failed');
  const before=await page.evaluate(()=>compChemFieldViewer.getView());
  const box=await page.locator('#electronic3d canvas').boundingBox();
  await page.mouse.move(box.x+box.width/2,box.y+box.height/2);await page.mouse.down();await page.mouse.move(box.x+box.width/2+60,box.y+box.height/2+30,{steps:8});await page.mouse.up();
  if(JSON.stringify(before)===JSON.stringify(await page.evaluate(()=>compChemFieldViewer.getView())))throw Error('Rotation failed');
  await page.evaluate(()=>{const el=document.getElementById('jablonski');el.emit('plotly_click',{points:[{customdata:photophysics.transitions[0]}]});});
  if(!(await page.locator('#transition-detail').innerText()).includes('absorption'))throw Error('Transition details missing');
  await page.locator('#ui-language').selectOption('en');
  await page.screenshot({path:'target/excited-workflow/electronic-desktop.png',fullPage:true});
  await page.setViewportSize({width:390,height:844});await page.waitForTimeout(300);
  if(!(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth+1)))throw Error('Mobile overflow');
  await page.screenshot({path:'target/excited-workflow/electronic-mobile.png',fullPage:true});
  if(errors.length||external.length)throw Error(JSON.stringify({errors,external}));
  return {passed:true,offline:true,mo_selection:true,isovalue_control:true,rotation:true,jablonski_details:true,mobile_fits:true,errors,external};
}
