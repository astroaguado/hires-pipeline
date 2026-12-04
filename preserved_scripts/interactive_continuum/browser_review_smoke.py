"""Exercise the local UI in headless Chrome without saving user sessions."""
import base64,hashlib,json,os,socket,struct,subprocess,tempfile,time,urllib.request
from pathlib import Path

def readn(f,n):
 b=b''
 while len(b)<n:
  q=f.read(n-len(b))
  if not q:raise EOFError
  b+=q
 return b
with tempfile.TemporaryDirectory(prefix='hires_ui_smoke_') as td:
 proc=subprocess.Popen(['/usr/bin/google-chrome','--headless','--no-sandbox','--disable-gpu','--disable-dev-shm-usage','--remote-debugging-port=0','--window-size=1440,1500','--user-data-dir='+td,'http://127.0.0.1:8765'],stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
 try:
  path=Path(td)/'DevToolsActivePort'
  for _ in range(150):
   if path.exists():break
   time.sleep(.1)
  port=int(path.read_text().splitlines()[0]);pages=json.load(urllib.request.urlopen(f'http://127.0.0.1:{port}/json/list'));url=next(p['webSocketDebuggerUrl'] for p in pages if p['type']=='page');route=url.split(str(port),1)[1]
  sock=socket.create_connection(('127.0.0.1',port));sock.settimeout(30);f=sock.makefile('rb');key=base64.b64encode(os.urandom(16)).decode()
  sock.sendall(f'GET {route} HTTP/1.1\r\nHost: 127.0.0.1:{port}\r\nUpgrade: websocket\r\nConnection: Upgrade\r\nSec-WebSocket-Key: {key}\r\nSec-WebSocket-Version: 13\r\n\r\n'.encode());assert b'101' in f.readline()
  while f.readline()!=b'\r\n':pass
  counter=0
  def call(method,params={}):
   global counter
   counter+=1;data=json.dumps(dict(id=counter,method=method,params=params)).encode();mask=os.urandom(4);n=len(data);head=bytes([0x81,0x80|n]) if n<126 else bytes([0x81,0xfe])+struct.pack('!H',n) if n<65536 else bytes([0x81,0xff])+struct.pack('!Q',n);sock.sendall(head+mask+bytes(v^mask[i%4] for i,v in enumerate(data)))
   while True:
    first,second=readn(f,2);length=second&127
    if length==126:length=struct.unpack('!H',readn(f,2))[0]
    elif length==127:length=struct.unpack('!Q',readn(f,8))[0]
    payload=readn(f,length);msg=json.loads(payload)
    if msg.get('id')==counter:
     if 'error' in msg:raise RuntimeError(msg['error'])
     return msg['result']
  def js(code):
   r=call('Runtime.evaluate',dict(expression=code,awaitPromise=True,returnByValue=True))
   if 'exceptionDetails' in r:raise RuntimeError(r['exceptionDetails'])
   return r['result'].get('value')
  for _ in range(100):
   if js("typeof current !== 'undefined' && current !== null"):break
   time.sleep(.1)
  results=[]
  for obj in ['83069','9103']:
   r=js("(async()=>{$('object').value='"+obj+"';$('ccd').value='1';$('order').value='16';dirty=false;await load();await $('reviewCCD').onclick();await refreshExposures();return {object:current.object,error:current.fit_error,exposures:exposureData?.exposures.length,overlaps:overviewData?.overlaps.length,paths:$('overviewPlot').querySelectorAll('path').length};})()")
   assert r['error'] is None and r['exposures'] in (4,18) and r['overlaps']>0 and r['paths']==2,r
   r['mask']=js("(async()=>{const name=$('exposure').value,w=exposureData.w.filter(Number.isFinite),lo=w[Math.floor(w.length*.4)],hi=w[Math.floor(w.length*.45)];combination.masks={[name]:[[lo,hi]]};combination.enabled=true;syncReview();recordEdit();await preview();await refreshExposures();const ex=exposureData.exposures.find(e=>e.exposure===name);return {masked:ex.masked.filter(Boolean).length,zero:ex.weight.every((x,i)=>!ex.masked[i]||x===0),enabled:current.params.combination.enabled};})()")
   assert r['mask']['masked']>0 and r['mask']['zero'] and r['mask']['enabled'],r
   r['undo']=js("(async()=>{$('undoEdit').onclick();clearTimeout(timer);await preview();return {enabled:current.params.combination.enabled};})()")
   assert not r['undo']['enabled'],r
   r['rv']=js("(async()=>{dirty=false;await $('rvRegion').onclick();return {range:reviewRange,order:current.order+1,rows:$('rvTable').querySelectorAll('tr').length,feature:exposureData.rv_region};})()")
   assert r['rv']['range']==r['rv']['feature'] and r['rv']['rows']==r['exposures']+1,r
   results.append(r)
  js("$('exposurePlot').scrollIntoView()")
  screenshot=call('Page.captureScreenshot',dict(format='png'));Path('/tmp/hires_review_exposures.png').write_bytes(base64.b64decode(screenshot['data']))
  js("(async()=>{await $('reviewCCD').onclick();$('reviewCCD').scrollIntoView();})()")
  screenshot=call('Page.captureScreenshot',dict(format='png'));Path('/tmp/hires_review_tools.png').write_bytes(base64.b64decode(screenshot['data']))
  print(json.dumps(results))
 finally:
  proc.terminate()
  try:proc.wait(timeout=10)
  except subprocess.TimeoutExpired:proc.kill();proc.wait()
