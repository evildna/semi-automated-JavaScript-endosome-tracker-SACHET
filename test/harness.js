
// Test harness: stubs ImageJ + SACHET plugin classes and exercises the script's
// control flow on a synthetic 2-channel, 6-frame series. Not a numerical test.

var LOG = [];
function importClass(x){}
var Packages = new Proxy_stub();
function Proxy_stub(){}

// --- stubbed ImageJ API --------------------------------------------------
var IJ = {
  getImage: function(){ return imp_stub; },
  log: function(s){ LOG.push("log:"+s); },
  error: function(a,b){ LOG.push("error:"+b); throw "IJ.error"; },
  showProgress: function(a,b){},
  showMessage: function(a,b){ LOG.push("msg:"+b); }
};
function Prefs(){}
Prefs.set = function(k,v){ LOG.push("pref:"+k+"="+v); };

function FloatProcessor(w,h){
  this.w=w; this.h=h; this.px=new Array(w*h);
  for(var i=0;i<w*h;i++) this.px[i]=0;
  this.getf=function(i){return this.px[i];};
  this.setf=function(i,v){this.px[i]=v;};
  this.duplicate=function(){ var f=new FloatProcessor(this.w,this.h);
    for(var i=0;i<this.w*this.h;i++) f.px[i]=this.px[i]; return f; };
}
function ImagePlus(title, ip){
  this.title=title; this.ip=ip; this.overlay=new Overlay();
  this.setProcessor=function(p){this.ip=p;};
  this.setRoi=function(r){this.roi=r;};
  this.getOverlay=function(){ return this.overlay; };
  this.getTitle=function(){return this.title;};
}
function PointRoi(x,y){ this.x=x; this.y=y;
  this.getFloatPolygon=function(){ return {xpoints:[this.x], ypoints:[this.y]}; };
}
function OvalRoi(x,y,w,h){ this.x=x;this.y=y;this.w=w;this.h=h;
  this.getTPosition=function(){return this.t||0;};
  this.setPosition=function(c,z,t){this.c=c;this.z=z;this.t=t;};
}
function Overlay(){
  this.rois=[];
  this.add=function(r){this.rois.push(r);};
  this.clear=function(){this.rois=[];};
  this.size=function(){return this.rois.length;};
  this.toArray=function(){return this.rois;};
  this.duplicate=function(){ var o=new Overlay(); o.rois=this.rois.slice(); return o; };
}
function Plot(t,x,y,xs,ys){ LOG.push("plot:n="+xs.length);
  this.setColor=function(){}; this.addPoints=function(){};
  this.addLegend=function(){}; this.setLimitsToFit=function(){}; this.show=function(){};
}
Plot.LINE = 2;
var Arrays = { copyOf: function(a,n){ return a.slice(0,n); } };

// dialog: scripted answers
var DIALOG_ANSWERS = [];
function NonBlockingGenericDialog(t){
  this.msg="";
  this.addMessage=function(m){this.msg=m;};
  this.showDialog=function(){ this.cancel = DIALOG_ANSWERS.length ? !DIALOG_ANSWERS.shift() : true; };
  this.wasCanceled=function(){ return this.cancel; };
}

// --- stubbed plugin ------------------------------------------------------
var FAIL_FRAMES = {};   // frame -> true means the fit fails
var CURRENT_FRAME = 0;

function ResultsTable(){
  this.rows=[]; this.headings=["channel","frame","z slice","Area","Median Radius"];
  this.getCounter=function(){return this.rows.length;};
  this.getHeadings=function(){return this.headings;};
  this.setValue=function(c,r,v){ if(!this.rows[r]) this.rows[r]={}; 
      var k=(typeof c==="number")?(this.headings[c]||("c"+c)):c; this.rows[r][k]=v; };
  this.addValue=function(k,v){ var r=this.rows.length-1;
      if(r<0){this.rows.push({}); r=0;} this.rows[r][k]=v;
      if(this.headings.indexOf(k)<0) this.headings.push(k); };
  this.getValueAsDouble=function(c,r){ var k=this.headings[c]; var v=this.rows[r]?this.rows[r][k]:0;
      return (typeof v==="number")?v:0; };
  this.deleteRow=function(r){ this.rows.splice(r,1); };
  this.show=function(n){ LOG.push("table.show:"+this.rows.length); };
}
function Measurement(x,y,r){
  this.median_radius=r;
  this.getCentroid=function(){return {x:x,y:y};};
  // Stateful, as in the real plugin: getAreaGrowShrink() returns the pixel count of the LAST
  // compute_sum_intensity() call (a stale value, 7, before any call), so that reading the area before
  // the sum is detected by the equivalence test (normalisation-order fix, 2026-10-04).
  this._lastCount=7;
  this.getAreaGrowShrink=function(){return this._lastCount;};
  this.compute_sum_intensity=function(ip){ var s=0, n=0; for(var i=0;i<50;i++){ var v=ip.getf(i); s+=v; if(v>0) n++; } this._lastCount=(n>0?n:50)+((ip._id|0)%3); return s; };
}
function PolarLines(){
  this.line_length=10; this.num_angles=20;
  this.table=new ResultsTable();
  this.measument=null; this.hull_measument=null;
  this.loadPreference=function(){ LOG.push("loadPreference"); };
  this.process=function(img){
    if(FAIL_FRAMES[CURRENT_FRAME]){
      this.measument=new Measurement(5,5,0.5);       // below MIN_MEDIAN_RADIUS
      this.hull_measument=null;
      this.table.rows.push({});                      // partial row, as plugin may do
      img.overlay=new Overlay();
      return true;
    }
    this.measument=new Measurement(5,5,4);
    this.hull_measument=new Measurement(5,5,4);
    this.table.rows.push({});
    var o=new Overlay(); o.add(new OvalRoi(1,1,2,2)); img.overlay=o;
    return true;
  };
}
function MinimumErrorSolver(){
  this.setGaussianKernel=function(s,b){ LOG.push("sigma:"+s); };
  this.MinimumError_AMP=function(ip,roi){ return ip; };
}

// --- synthetic image -----------------------------------------------------
var W=16,H=16;
var chA=new FloatProcessor(W,H), chB=new FloatProcessor(W,H);
for(var i=0;i<W*H;i++){ chA.px[i]=100+i; chB.px[i]=50+i; }
var imp_stub = {
  _t:1,_c:1,_z:1,
  getNChannels:function(){return 2;}, getNFrames:function(){return 6;},
  getNSlices:function(){return 1;}, getWidth:function(){return W;}, getHeight:function(){return H;},
  getT:function(){return this._t;}, getZ:function(){return this._z;},
  setT:function(t){this._t=t; CURRENT_FRAME=t;}, setC:function(c){this._c=c;},
  getProcessor:function(){ return this._c===1?chA:chB; },
  getRoi:function(){return this.roi;}, setRoi:function(r){this.roi=r;},
  setOverlay:function(o){this.overlay=o;}, getTitle:function(){return "test";},
  roi: new PointRoi(8,8)
};
