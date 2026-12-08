#!/usr/bin/env python3
"""Browser-based binary cristae annotation within ONE refined mitochondrion per patch.

Local only; no Napari/Qt required. Annotate 0=non-cristae and 1=visible 2D
cristae profile (intracristal space and bounding membrane where resolvable).

Serve:  python annotate_cristae_browser.py --workspace ../cristae_binary_workspace
Export: python annotate_cristae_browser.py --workspace ... --export ../cristae_binary_dataset
"""
from __future__ import annotations
import argparse
import csv
import io
import json
from http.server import BaseHTTPRequestHandler,ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs,urlparse
import numpy as np
import tifffile
from PIL import Image
from .cristae_common import write_json

HTML = r'''<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>Cristae binary annotation</title>
<style>
*{box-sizing:border-box}body{margin:0;background:#141b23;color:#eaf0f6;font:14px system-ui,Arial,sans-serif}
header{padding:13px 18px;background:#263645;font-size:17px;font-weight:700}
main{display:grid;grid-template-columns:minmax(500px,1fr) 340px;gap:15px;padding:14px}
section{background:#24313e;border:1px solid #485a6b;border-radius:8px;padding:13px}
canvas{display:block;width:100%;max-width:780px;image-rendering:pixelated;border:1px solid #718293;touch-action:none;cursor:crosshair;background:#2a3038}
select,button,input{background:#394b5d;color:white;border:1px solid #7f8fa2;border-radius:5px;padding:8px;margin:3px}
select{width:100%}button{cursor:pointer}button:hover{background:#52677c}.primary{background:#197a68}.danger{background:#8c4d50}
.row{margin:9px 0;display:flex;align-items:center;flex-wrap:wrap;gap:3px}label{display:block;color:#c7d4e0;margin:10px 0 5px}
small{color:#b9c7d4;line-height:1.5;display:block}#msg{min-height:40px;white-space:pre-wrap;color:#c9d9e7;word-break:break-word}
@media(max-width:1000px){main{grid-template-columns:1fr}}
</style></head><body>
<header>Binary Cristae Annotator · 13,500× TEM · yellow = mitochondrial boundary · turquoise = cristae</header>
<main><section>
<div id="title">Loading...</div><canvas id="canvas" width="512" height="512"></canvas>
<div class="row"><button id="zoom_in">Zoom +</button><button id="zoom_out">Zoom −</button><button id="overlay">Hide overlays</button></div>
<small>Zoom enlarges the 512×512 patch. Draw only cristae within the yellow mitochondrial contour. The software automatically clips annotations to the mitochondrial mask.</small>
</section><section>
<label>Annotation patch</label><select id="items"></select>
<div class="row"><button id="prev">Previous</button><button id="next">Next</button></div>
<div id="meta"></div>
<label>Drawing tool</label><select id="tool">
<option value="brush">Brush: ADD cristae (drag)</option>
<option value="erase">Brush: ERASE (drag)</option>
<option value="polygon">Polygon: ADD cristae (click points)</option>
<option value="polygon-erase">Polygon: ERASE (click points)</option>
</select>
<label>Brush radius in native pixels</label><input type="number" id="radius" min="1" max="50" value="3" style="width:80px">
<div class="row"><button id="finish">Finish polygon</button><button id="cancel">Cancel polygon</button><button id="undo">Undo</button></div>
<div class="row"><button class="primary" id="reviewed">Save REVIEWED</button><button id="progress">Save in progress</button><button id="uncertain">Save UNCERTAIN</button></div>
<button class="danger" id="clear">Clear cristae mask</button>
<div id="msg">Ready</div>
<small>Use small brush strokes for thin cristae. Label the entire *visible 2D profile* consistently; do not label the outer mitochondrial membrane or matrix texture. All-zero reviewed masks require explicit confirmation.</small>
</section></main>
<script>
const C=document.getElementById('canvas'),ctx=C.getContext('2d');
const E=id=>document.getElementById(id);
let items=[],idx=0,w=512,h=512,mito=[],lab=[],original=null,dirty=false,overlay=true,history=[],poly=[],drawing=false,zoom=1;
function info(s){E('msg').textContent=s}
function current(){return items[idx]}
function coords(e){let r=C.getBoundingClientRect();return [Math.floor((e.clientX-r.left)*C.width/r.width),Math.floor((e.clientY-r.top)*C.height/r.height)]}
function snap(){history.push(lab.slice());if(history.length>12)history.shift();dirty=true}
function paint(x,y,r,value){let rr=Math.max(1,Math.min(50,r));for(let yy=Math.max(0,y-rr); yy<=Math.min(h-1,y+rr);yy++)for(let xx=Math.max(0,x-rr);xx<=Math.min(w-1,x+rr);xx++)if((xx-x)**2+(yy-y)**2<=rr**2){let k=yy*w+xx;if(mito[k])lab[k]=value}}
function polygonFill(points,value){if(points.length<3){info('At least three polygon vertices are required');return}
 const tmp=document.createElement('canvas');tmp.width=w;tmp.height=h;const g=tmp.getContext('2d');
 g.fillStyle='white';g.beginPath();g.moveTo(points[0][0],points[0][1]);for(let q=1;q<points.length;q++)g.lineTo(points[q][0],points[q][1]);g.closePath();g.fill();
 const a=g.getImageData(0,0,w,h).data;snap();for(let k=0;k<w*h;k++)if(a[4*k+3]>0&&mito[k])lab[k]=value;
}
function draw(){if(!original)return;ctx.clearRect(0,0,w,h);ctx.drawImage(original,0,0,w,h);
 if(overlay){let a=ctx.getImageData(0,0,w,h),d=a.data;for(let y=0;y<h;y++)for(let x=0;x<w;x++){
 let k=y*w+x;if(lab[k]){d[4*k]=35;d[4*k+1]=216;d[4*k+2]=206;}
 if(mito[k] && (x===0||y===0||x===w-1||y===h-1||!mito[k-1]||!mito[k+1]||!mito[k-w]||!mito[k+w])){
 d[4*k]=255;d[4*k+1]=215;d[4*k+2]=35;}
 }ctx.putImageData(a,0,0)}
 if(poly.length){ctx.strokeStyle='#ff71b7';ctx.lineWidth=2;ctx.beginPath();poly.forEach(([x,y],i)=>i?ctx.lineTo(x,y):ctx.moveTo(x,y));ctx.stroke();}}
async function refresh(){let a=await fetch('/api/list');items=await a.json();E('items').innerHTML='';items.forEach((e,i)=>{let o=document.createElement('option');o.value=i;o.textContent=`${e.group} | ${e.image} | mito ${e.mito_id} | ${e.status}`;E('items').appendChild(o)});if(items.length)await load(0);else info('No patches found')}
async function load(i){if(dirty){info('Unsaved changes: please save before switching images.');E('items').value=idx;return}
 idx=Math.max(0,Math.min(items.length-1,i));let id=current().id;let r=await fetch('/api/item?id='+encodeURIComponent(id));let obj=await r.json();
 if(!r.ok){info('Error '+obj.error);return}w=obj.width;h=obj.height;C.width=w;C.height=h;mito=obj.mito;lab=obj.labels;dirty=false;history=[];poly=[];
 let im=new Image();im.onload=()=>{original=im;draw()};im.src='/api/image?id='+encodeURIComponent(id);
 E('items').value=idx;E('meta').textContent=`${idx+1}/${items.length} | ${current().split} | sample: ${current().sample_id} | status: ${current().status}`;info('Image loaded')}
async function save(status){if(poly.length){info('Finish or cancel polygon before saving');return}
 if(status==='reviewed'&&!lab.some(v=>v>0)&&!confirm('No cristae annotated. Did you confirm this mitochondrion has no recognizable cristae?'))return;
 let r=await fetch('/api/save',{method:'POST',headers:{'Content-Type':'application/json'},body:JSON.stringify({id:current().id,status,labels:lab})});let a=await r.json();
 if(!r.ok){info('Save failed: '+a.error);return}dirty=false;history=[];items[idx].status=status;
 E('items').options[idx].textContent=`${current().group} | ${current().image} | mito ${current().mito_id} | ${status}`;
 E('meta').textContent=`${idx+1}/${items.length} | ${current().split} | sample: ${current().sample_id} | status: ${status}`;
 info('Saved: '+a.pixels+' cristae pixels inside mitochondrial mask');}
C.addEventListener('pointerdown',e=>{e.preventDefault();let [x,y]=coords(e),m=E('tool').value;if(x<0||y<0||x>=w||y>=h)return;
 if(m.startsWith('polygon')){poly.push([x,y]);draw();return}snap();drawing=true;C.setPointerCapture(e.pointerId);paint(x,y,+E('radius').value||3,m==='brush'?1:0);draw()});
C.addEventListener('pointermove',e=>{if(!drawing)return;let [x,y]=coords(e);paint(x,y,+E('radius').value||3,E('tool').value==='brush'?1:0);draw()});
C.addEventListener('pointerup',()=>{drawing=false});C.addEventListener('pointercancel',()=>{drawing=false});
E('finish').onclick=()=>{if(poly.length<3){info('Choose at least 3 polygon vertices');return}polygonFill(poly,E('tool').value==='polygon'?1:0);poly=[];draw()};
E('cancel').onclick=()=>{poly=[];draw()};E('undo').onclick=()=>{if(history.length){lab=history.pop();dirty=true;draw()}};
E('clear').onclick=()=>{if(confirm('Clear ALL cristae annotation pixels in this patch?')){snap();lab.fill(0);draw()}};
E('overlay').onclick=()=>{overlay=!overlay;E('overlay').textContent=overlay?'Hide overlays':'Show overlays';draw()};
E('zoom_in').onclick=()=>{zoom=Math.min(3,zoom*1.25);C.style.maxWidth=(780*zoom)+'px';C.style.width=(100*zoom)+'%'};
E('zoom_out').onclick=()=>{zoom=Math.max(.6,zoom/1.25);C.style.maxWidth=(780*zoom)+'px';C.style.width=(100*zoom)+'%'};
E('items').onchange=()=>load(+E('items').value);E('prev').onclick=()=>load(idx-1);E('next').onclick=()=>load(idx+1);
E('reviewed').onclick=()=>save('reviewed');E('progress').onclick=()=>save('in_progress');E('uncertain').onclick=()=>save('uncertain');
window.addEventListener('beforeunload',e=>{if(dirty){e.preventDefault();e.returnValue=''}});
refresh().catch(e=>info('Initialization failed: '+e.message));
</script></body></html>'''


def export(workspace, dest):
    """Export reviewed annotation triplets to train and validation folders.

    Args:
        workspace: Directory containing patch TIFFs and manifest.json.
        dest: New or empty output directory.

    Returns:
        List of exported metadata records. Writes TIFFs, metadata.csv and data_summary.json.
    """
    workspace, dest = Path(workspace), Path(dest)
    records=json.loads((workspace/'manifest.json').read_text(encoding='utf-8'))
    reviewed=[r for r in records if r['status']=='reviewed']
    if not reviewed: raise RuntimeError('No reviewed cristae annotations in workspace')
    if dest.exists() and any(dest.iterdir()):
        raise FileExistsError(f'Export destination must be empty to protect old data: {dest}')
    meta=[]
    for item in reviewed:
        ident=item['id']+'.tif'; split=item['split']
        destdir=dest/split/item['group']
        for typ in ('images','mito','masks'): (destdir/typ).mkdir(parents=True,exist_ok=True)
        a=tifffile.imread(workspace/'patches/images'/ident)
        mito=tifffile.imread(workspace/'patches/mito'/ident)
        cr=tifffile.imread(workspace/'patches/masks'/ident)
        if a.shape!=mito.shape or a.shape!=cr.shape or a.dtype!=np.uint8:
            raise ValueError(f'Invalid patch triplet: {ident}')
        if np.any((cr>0)&(mito==0)):
            raise ValueError(f'Annotation outside parent mitochondrion: {ident}')
        for typ,data in [('images',a),('mito',(mito>0).astype('uint8')),('masks',(cr>0).astype('uint8'))]:
            tifffile.imwrite(destdir/typ/ident,data,compression='zlib')
        meta.append({k:item[k] for k in ('id','group','image','sample_id','split','split_unit','mito_id','source')})
    dest.mkdir(parents=True,exist_ok=True)
    with (dest/'metadata.csv').open('w',newline='',encoding='utf-8') as f:
        writer=csv.DictWriter(f,fieldnames=list(meta[0]));writer.writeheader();writer.writerows(meta)
    with (dest/'data_summary.json').open('w') as f:
        json.dump({'n_reviewed':len(reviewed),'n_omitted':len(records)-len(reviewed),
                   'n_train':sum(r['split']=='train' for r in reviewed),
                   'n_val':sum(r['split']=='val' for r in reviewed),
                   'split_unit':sorted({r['split_unit'] for r in reviewed})},f,indent=2)
    print('Exported',len(reviewed),'reviewed annotation triplets to',dest)
    print('Train=',sum(r['split']=='train' for r in reviewed),'Val=',sum(r['split']=='val' for r in reviewed))
    if any(r['split_unit']=='image' for r in reviewed):
        print('WARNING: image-level split only. Do NOT claim biological replicate-independent validation.')
    return meta


def save_annotation(workspace, patch_id, labels, status):
    """Save a binary mask and review state for a prepared patch.

    Args:
        workspace: Patch workspace directory.
        patch_id: Existing patch ID in manifest.json.
        labels: Flat or 2D array of 0/1 values aligned with the target patch.
        status: reviewed, in_progress, or uncertain.

    Returns:
        Foreground pixel count. Writes the annotation TIFF and updates the manifest.
    """
    workspace = Path(workspace)
    manifest = workspace / 'manifest.json'
    records = json.loads(manifest.read_text(encoding='utf-8'))
    entry = next((row for row in records if row['id'] == patch_id), None)
    if entry is None:
        raise KeyError('Unknown patch id')
    if status not in ('reviewed', 'in_progress', 'uncertain'):
        raise ValueError('Bad status')
    path = workspace / 'patches/masks' / f"{entry['id']}.tif"
    mito = tifffile.imread(workspace / 'patches/mito' / path.name) > 0
    values = np.asarray(labels)
    if values.size != mito.size or not np.isin(values, [0, 1]).all():
        raise ValueError('Binary label array invalid')
    mask = values.reshape(mito.shape).astype('uint8')
    if np.any((mask > 0) & ~mito):
        raise ValueError('Cristae annotations must stay inside target mitochondrion')
    temp = path.with_name(path.stem + '.partial.tif')
    tifffile.imwrite(temp, mask, compression='zlib')
    temp.replace(path)
    entry['status'] = status
    write_json(manifest, records)
    return int(mask.sum())


def serve(workspace, host='127.0.0.1', port=8765):
    """Run the local browser annotation editor until stopped.

    Args:
        workspace: Directory containing patch TIFFs and manifest.json.
        host: IPv4 loopback hostname or address. Defaults to 127.0.0.1.
        port: TCP port, default 8765.

    Returns:
        None. Blocks while serving. Saves changes on request.
    """
    workspace = Path(workspace)
    if host not in ('127.0.0.1', 'localhost'):
        raise ValueError('Only localhost binding is allowed for this local annotation server')
    manifest=workspace/'manifest.json'
    if not manifest.is_file(): raise FileNotFoundError(f'Workspace manifest missing: {manifest}')
    import threading
    lock=threading.RLock()
    def load():
        """Return the latest workspace manifest rows."""
        return json.loads(manifest.read_text(encoding='utf-8'))
    class Handler(BaseHTTPRequestHandler):
        def send(self,data,typ='application/json',status=200):
            """Send a response for the editor.

            Args:
                data: JSON-serializable object or encoded body.
                typ: MIME type, default application/json.
                status: HTTP status code, default 200.

            Returns:
                None. Writes the response.
            """
            raw=json.dumps(data).encode('utf-8') if typ=='application/json' else data
            self.send_response(status);self.send_header('Content-Type',typ)
            self.send_header('Cache-Control','no-store')
            self.send_header('Content-Length',str(len(raw)));self.end_headers();self.wfile.write(raw)
        def item(self,id):
            """Look up a patch in the current manifest.

            Args:
                id: Patch identifier.

            Returns:
                Matching manifest row.
            """
            item=next((r for r in load() if r['id']==id),None)
            if item is None: raise KeyError('Unknown patch id')
            return item
        def do_GET(self):
            """Return the editor page, patch list, image or mask for this request."""
            q=urlparse(self.path);par=parse_qs(q.query);ident=par.get('id',[''])[0]
            try:
                with lock:
                    if q.path=='/': self.send(HTML.encode('utf-8'),'text/html; charset=utf-8');return
                    if q.path=='/api/list': self.send(load());return
                    if q.path in ('/api/item','/api/image'):
                        r=self.item(ident)
                        if q.path=='/api/image':
                            img=tifffile.imread(workspace/'patches/images'/f'{ident}.tif')
                            buf=io.BytesIO();Image.fromarray(img).save(buf,format='PNG')
                            self.send(buf.getvalue(),'image/png');return
                        mk=tifffile.imread(workspace/'patches/masks'/f'{ident}.tif')
                        mito=tifffile.imread(workspace/'patches/mito'/f'{ident}.tif')
                        self.send({'width':mk.shape[1],'height':mk.shape[0],
                                   'labels':(mk>0).astype('uint8').ravel().tolist(),
                                   'mito':(mito>0).astype('uint8').ravel().tolist()});return
                    self.send({'error':'Unknown route'},status=404)
            except Exception as e:self.send({'error':str(e)},status=400)
        def do_POST(self):
            """Handle a save request for a binary annotation and review status."""
            if self.path!='/api/save':self.send({'error':'Unknown route'},status=404);return
            try:
                n=int(self.headers.get('Content-Length','0'))
                if n<1 or n>8_000_000: raise ValueError('Invalid JSON size')
                body=json.loads(self.rfile.read(n))
                with lock:
                    pixels = save_annotation(workspace, body.get('id', ''),
                                             body['labels'], body.get('status'))
                    self.send({'ok': True, 'pixels': pixels})
            except Exception as e:self.send({'error':str(e)},status=400)
        def log_message(self,format,*args):
            """Suppress per-request console logging.

            Args:
                format: HTTP logging format string.
                args: Values for the format string.

            Returns:
                None.
            """
            return
    server=ThreadingHTTPServer((host,port),Handler)
    print(f'Open http://{host}:{port}/ on THIS computer. Ctrl+C to stop.')
    try:server.serve_forever()
    except KeyboardInterrupt:pass
    finally:server.server_close()


def main(argv=None):
    """Launch annotation or export from command arguments.

    Args:
        argv: Argument strings or None to use process arguments.

    Returns:
        0 on successful completion.
    """
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--workspace',type=Path,required=True)
    p.add_argument('--export',type=Path)
    p.add_argument('--host',default='127.0.0.1')
    p.add_argument('--port',type=int,default=8765)
    a=p.parse_args(argv)
    if a.export: export(a.workspace,a.export)
    else: serve(a.workspace,a.host,a.port)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
