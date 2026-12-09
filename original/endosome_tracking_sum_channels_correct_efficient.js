importClass(Packages.ij.IJ);
importClass(Packages.ij.gui.PointRoi);
importClass(Packages.com.mycompany.lineinterpolate.PolarLines);
importClass(Packages.com.mycompany.bayesian.MinimumErrorSolver);
importClass(Packages.ij.gui.Plot);
importClass(Packages.ij.gui.Overlay);
importClass(Packages.ij.gui.OvalRoi);
importClass(Packages.ij.gui.PointRoi);
importClass(Packages.ij.gui.NonBlockingGenericDialog);
importClass(Packages.java.util.Arrays);
importClass(Packages.ij.process.FloatProcessor);
importClass(Packages.ij.ImagePlus);

DoubleArray = Java.type("double[]");
imp = IJ.getImage();

var num_channels = imp.getNChannels();
var num_frames = imp.getNFrames();
var num_slices = imp.getNSlices();

var w = imp.getWidth();
var h = imp.getHeight();
var img_size = w*h;

t = imp.getT();
z = imp.getZ();
nframes = num_frames - t + 1;

frames = new DoubleArray(nframes);
intensitys_green = new DoubleArray(nframes);
intensitys_red = new DoubleArray(nframes);

// ROI finder
polars = new PolarLines();
//table = polars.table;

// record all overlays
overlay = new Overlay();

ip_merge = new FloatProcessor(w,h); 
img_merge = new ImagePlus("merge_"+imp.getTitle(), ip_merge);
//img_merge.show();

ip_bayesian = new FloatProcessor(w,h);
img_bayesian = new ImagePlus("baysian_"+imp.getTitle(), ip_bayesian);
//img_bayesian.show();

// Bayesian Solver
use_bayesian = true; //false; //
solver = new MinimumErrorSolver();
var sigma = 1.5; //change the blob size here to match a Gaussian.
solver.setGaussianKernel(sigma, false);
//solver = new BayesianSloverCircle();
//solver.sigma = 1.5; //change the blob size here to match a Gaussian.
//solver.scaling_steps = 1; //remain unchanged
//solver.min_radius = 0;    //remain unchanged
//solver.max_radius = 0;    //remain unchanged

IJ.log("frame no.\t Avg Intensity(Red)\t Avg Intensity(Green)");
// iterate all frames in time series starting from f0.
endT = t;
for(var f=t;f<=num_frames;f++){			
	var point = imp.getRoi();	
	var circl_roi = creat_circle_roi(point);
	
	imp.setT(f);	
	endT=f;
	
	imp.setC(1);	
	var ip_red = imp.getProcessor().duplicate();
	//var ip_red = imp.getProcessor();
	imp.setC(2);
	//var ip_green = imp.getProcessor().duplicate();
	var ip_green = imp.getProcessor();
	for(var p=0; p<img_size; p++){
		var tt = ip_red.getf(p) + ip_green.getf(p);
		ip_merge.setf(p, tt);
	}
	
	//img_merge.updateImage();
	if(use_bayesian){
		//solver.process(img_merge);		
		//img_bayesian.setProcessor(solver.getAmpImg());
		var amp = solver.MinimumError_AMP(ip_merge, circl_roi);		
		img_bayesian.setProcessor(amp);
	}
	else img_bayesian.setProcessor(ip_merge);
	
	img_bayesian.setRoi(point);
	//check the continuity 
	var suc = polars.process(img_bayesian);
	var nrows = polars.table.getCounter();
	
	if(polars.measument==null) suc = false;
	if(suc){
		var centroid = polars.measument.getCentroid();		
		if(polars.hull_measument!=null) centroid = polars.hull_measument.getCentroid();			
		imp.setRoi(new PointRoi(centroid.x, centroid.y));	
		
		if(polars.measument.median_radius<2) suc = false;
		//else if(suc && polars.measument.getCircirularity()<0.6) suc = false;
		polars.table.setValue(0, nrows-1, "1+2");
		polars.table.setValue(1, nrows-1, f);
		polars.table.setValue(2, nrows-1, z);
		//IJ.log(""+suc);
		//IJ.log(""+nrows);
	}
	
	if(!suc){
		imp.setOverlay(overlay);
		var gd = new NonBlockingGenericDialog("Warning");
		gd.addMessage("Lose the trajectory, please pick a point to continue");
		gd.showDialog();
		if(gd.wasCanceled()) break;		
		else {
			f=f-1;	
			if(nrows>0) polars.table.deleteRow(nrows-1);	
			continue;
		}
	}

	var ft = f-t;
	frames[ft] = f;
	
	if(polars.hull_measument!=null){
		intensitys_green[ft] = polars.hull_measument.compute_sum_intensity(ip_green)/polars.hull_measument.getAreaGrowShrink();
		intensitys_red[ft] = polars.hull_measument.compute_sum_intensity(ip_red)/polars.hull_measument.getAreaGrowShrink();
	}
	else{
		intensitys_green[ft] = polars.measument.compute_sum_intensity(ip_green)/polars.measument.getAreaGrowShrink();
		intensitys_red[ft] = polars.measument.compute_sum_intensity(ip_red)/polars.measument.getAreaGrowShrink();	
	}

	polars.table.addValue("AVG Intensity-Red", intensitys_red[ft]);
	polars.table.addValue("AVG Intensity-Green", intensitys_green[ft]);
	IJ.log("" + f + "\t" + intensitys_red[ft] + "\t" + intensitys_green[ft]);
	
	var local_overlay = img_bayesian.getOverlay().duplicate();
	var nrois = local_overlay.size();
	if(nrois>0){
		var rois = local_overlay.toArray();
		for(var i=0; i<nrois; i++) {
			var roi = rois[i];
			roi.setPosition(2,z,f);
			overlay.add(roi);
		}
	}	

	//
	IJ.showProgress(f, num_frames);
}

// update the table
polars.table.show("Polygon Metric");
IJ.showProgress(1.0);
imp.setOverlay(overlay);

while(true){
	var gd = new NonBlockingGenericDialog("Warning");
	gd.addMessage("manually correct trajectory in current frame? \n\tplease pick a point and press 'OK' to correct; \n\totherwise, press 'Cancel' to finish tracking");
	gd.showDialog();
	if(gd.wasCanceled()) break;		
	
	var f0=imp.getT();
	if(f0>=t && f0<=endT) correct_manually(f0);
	else IJ.showMessage("frame no is out of range");
}

if(endT>t){
	var newlength = endT-t+1;
	var sub_frames = Arrays.copyOf(frames,newlength);
	var sub_intensitys_green = Arrays.copyOf(intensitys_green, newlength);
	
	var plot_intensitys = new Plot("intensity", "frame number", "intensity avg", sub_frames, sub_intensitys_green);
	
	plot_intensitys.setColor("red");
	var sub_intensitys_red = Arrays.copyOf(intensitys_red, newlength);
	plot_intensitys.addPoints(sub_frames, sub_intensitys_red, Plot.LINE);	
	plot_intensitys.setColor("green");
	plot_intensitys.addLegend("Green\nRed");
	plot_intensitys.setLimitsToFit(true);

	plot_intensitys.show();
}

function creat_circle_roi(point){
	var po = point.getFloatPolygon();
	var x0 = po.xpoints[0];
	var y0 = po.ypoints[0];
	var circl_radius = polars.line_length + 1;
	var circl_width = 2*circl_radius + 1; 
	var circl_roi = new OvalRoi(x0-circl_radius, y0-circl_radius, circl_width, circl_width);
	return circl_roi;
}

function correct_manually(f0){
	var local_overlay = overlay.duplicate();
	overlay.clear();
	var nrois = local_overlay.size();
	if(nrois>0){
		var rois = local_overlay.toArray();
		for(var i=0; i<nrois; i++) {
			var roi = rois[i];
			if(roi.getTPosition()!=f0) overlay.add(roi);
		}
	}	
	
	// iterate all frames in time series starting from f0.
	for(var f=f0;f<=f0;f++){			
		var point = imp.getRoi();	
		var circl_roi = creat_circle_roi(point);
	
		imp.setT(f);	
		imp.setC(1);	
		var ip_red = imp.getProcessor().duplicate();
		//var ip_red = imp.getProcessor();
		imp.setC(2);
		//var ip_green = imp.getProcessor().duplicate();
		var ip_green = imp.getProcessor();
		for(var p=0; p<img_size; p++){
			var tt = ip_red.getf(p) + ip_green.getf(p);
			ip_merge.setf(p, tt);
		}
		
		//img_merge.updateImage();
		if(use_bayesian){
			//solver.process(img_merge);
			//img_bayesian.setProcessor(solver.getAmpImg());
			var amp = solver.MinimumError_AMP(ip_merge, circl_roi);		
			img_bayesian.setProcessor(amp);
		}
		else img_bayesian.setProcessor(ip_merge);
		
		img_bayesian.setRoi(point);
		//check the continuity 
		var suc = polars.process(img_bayesian);
		var nrows = polars.table.getCounter();
		
		if(polars.measument==null) suc = false;
		if(suc){
			var centroid = polars.measument.getCentroid();		
			if(polars.hull_measument!=null) centroid = polars.hull_measument.getCentroid();			
			imp.setRoi(new PointRoi(centroid.x, centroid.y));	
			
			if(polars.measument.median_radius<2) suc = false;
			//else if(suc && polars.measument.getCircirularity()<0.6) suc = false;
			polars.table.setValue(0, nrows-1, "1+2");
			polars.table.setValue(1, nrows-1, f);
			polars.table.setValue(2, nrows-1, z);
			//IJ.log(""+suc);
			//IJ.log(""+nrows);
		}
		
		if(!suc){
			imp.setOverlay(overlay);
			var gd = new NonBlockingGenericDialog("Warning");
			gd.addMessage("Lose the trajectory, please pick a point to continue");
			gd.showDialog();
			if(gd.wasCanceled()) break;		
			else {
				f=f-1;	
				if(nrows>0) polars.table.deleteRow(nrows-1);	
				continue;
			}
		}
	
		var ft = f-t;
		frames[ft] = f;
		
		if(polars.hull_measument!=null){
			intensitys_green[ft] = polars.hull_measument.compute_sum_intensity(ip_green)/polars.hull_measument.getAreaGrowShrink();
			intensitys_red[ft] = polars.hull_measument.compute_sum_intensity(ip_red)/polars.hull_measument.getAreaGrowShrink();
		}
		else{
			intensitys_green[ft] = polars.measument.compute_sum_intensity(ip_green)/polars.measument.getAreaGrowShrink();
			intensitys_red[ft] = polars.measument.compute_sum_intensity(ip_red)/polars.measument.getAreaGrowShrink();	
		}
	
		polars.table.addValue("AVG Intensity-Red", intensitys_red[ft]);
		polars.table.addValue("AVG Intensity-Green", intensitys_green[ft]);
		IJ.log("" + f + "\t" + intensitys_red[ft] + "\t" + intensitys_green[ft]);
		
		local_overlay = img_bayesian.getOverlay().duplicate();
		nrois = local_overlay.size();
		if(nrois>0){
			var rois = local_overlay.toArray();
			for(var i=0; i<nrois; i++) {
				var roi = rois[i];
				roi.setPosition(2,z,f);
				overlay.add(roi);
			}
		}	

		copyLastRowDelete(ft);
	}
	
	// update the table
	polars.table.show("Polygon Metric");
	imp.setOverlay(overlay);
}

function copyLastRowDelete(row){
	var nrows = polars.table.getCounter();
	var headings = polars.table.getHeadings();
	var ncols = headings.length;
	for(var c=0; c<ncols; c++) 
		polars.table.setValue(c, row,  polars.table.getValueAsDouble(c, nrows-1));
	polars.table.deleteRow(nrows-1);
}
