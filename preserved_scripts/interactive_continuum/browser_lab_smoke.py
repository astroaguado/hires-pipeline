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
   r=js("(async()=>{$('object').value='"+obj+"';$('ccd').value='1';$('order').value='16';dirty=false;await load();await $('qaBuild').onclick();await $('jointLoad').onclick();const lo=+$('jointPlot').dataset.lo,hi=+$('jointPlot').dataset.hi; jointWindows=[[lo+.15*(hi-lo),lo+.3*(hi-lo)],[lo+.65*(hi-lo),lo+.8*(hi-lo)]];await $('jointPreview').onclick();await $('sensitivity').onclick();await $('scaleLoad').onclick();await $('scalePreview').onclick();await $('detInspect').onclick();return {object:current.object,cells:qaData?.cells.length,joint:!!jointToken,sensitivity:$('sensTable').querySelectorAll('tr').length,scaling:!!scaleToken,detector:$('detCutout').getAttribute('src')?.startsWith('data:'),status:$('status').textContent};})()")
   assert r['cells']>100 and r['joint'] and r['sensitivity']>3 and r['scaling'] and r['detector'],r
   results.append(r)
  js("$('detectorPanel').open=true;$('detectorPanel').scrollIntoView()")
  screenshot=call('Page.captureScreenshot',dict(format='png'));Path('/tmp/hires_lab_detector.png').write_bytes(base64.b64decode(screenshot['data']))
  print(json.dumps(results))

 finally:
  proc.terminate()
  try:proc.wait(timeout=10)
  except subprocess.TimeoutExpired:proc.kill();proc.wait()
