/*
 * To change this license header, choose License Headers in Project Properties.
 * To change this template file, choose Tools | Templates
 * and open the template in the editor.
 */
package com.mycompany.lineinterpolate;

import ij.process.FloatPolygon;
import java.awt.geom.Line2D;
import java.awt.geom.Point2D;

/**
 *
 * @author xiaochun
 */
public class MeasurementSubPixel {
    public static FloatPolygon getFloatConvexHull(FloatPolygon p) {
		//FloatPolygon p = getFloatPolygon();
                
		int n = p.npoints;
		float[] xx = new float[n];
		float[] yy = new float[n];
		int n2 = 0;
		float smallestY = Float.MAX_VALUE;
		float x, y;
		for (int i=0; i<n; i++) {
			y = p.ypoints[i];
			if (y<smallestY)
			smallestY = y;
		}
		float smallestX = Float.MAX_VALUE;
		int p1 = 0;
		for (int i=0; i<n; i++) {
			x = p.xpoints[i];
			y = p.ypoints[i];
			if (y==smallestY && x<smallestX) {
				smallestX = x;
				p1 = i;
			}
		}
		int pstart = p1;
		float x1, y1, x2, y2, x3, y3;
		int p2, p3;
		float determinate;
		int count = 0;
		do {
			x1 = p.xpoints[p1];
			y1 = p.ypoints[p1];
			p2 = p1+1; if (p2==n) p2=0;
			x2 = p.xpoints[p2];
			y2 = p.ypoints[p2];
			p3 = p2+1; if (p3==n) p3=0;
			do {
				x3 = p.xpoints[p3];
				y3 = p.ypoints[p3];
				determinate = x1*(y2-y3)-y1*(x2-x3)+(y3*x2-y2*x3);
				if (determinate>0)
					{x2=x3; y2=y3; p2=p3;}
				p3 += 1;
				if (p3==n) p3 = 0;
			} while (p3!=p1);
			if (n2<n) { 
				xx[n2] = x1;
				yy[n2] = y1;
				n2++;
			} else {
				count++;
				if (count>10) return null;
			}
			p1 = p2;
		} while (p1!=pstart);
		return new FloatPolygon(xx, yy, n2);
	}
    
   public static Point2D.Double getIntersection(final Line2D.Double line1, final Line2D.Double line2) {
        final double x1,y1, x2,y2, x3,y3, x4,y4;
        x1 = line1.x1; y1 = line1.y1; x2 = line1.x2; y2 = line1.y2;
        x3 = line2.x1; y3 = line2.y1; x4 = line2.x2; y4 = line2.y2;
        double det = (x1 - x2)*(y3 - y4) - (y1 - y2)*(x3 - x4);
        if(det!=0){
            final double x = ((x2 - x1)*(x3*y4 - x4*y3) - (x4 - x3)*(x1*y2 - x2*y1)) /det;
            final double y = ((y3 - y4)*(x1*y2 - x2*y1) - (y1 - y2)*(x3*y4 - x4*y3)) /det;
            return new Point2D.Double(x, y);
        }
        
        return null;
    }
   
   /**
   * Compute the intersection between two line segments, or two lines
   * of infinite length.
   * 
   * @param  x0              X coordinate first end point first line segment.
   * @param  y0              Y coordinate first end point first line segment.
   * @param  x1              X coordinate second end point first line segment.
   * @param  y1              Y coordinate second end point first line segment.
   * @param  x2              X coordinate first end point second line segment.
   * @param  y2              Y coordinate first end point second line segment.
   * @param  x3              X coordinate second end point second line segment.
   * @param  y3              Y coordinate second end point second line segment.   
   * @return intersection point
   */
  public static Point2D.Double findLineSegmentIntersection (double x0, double y0,
                                                 double x1, double y1,
                                                 double x2, double y2,
                                                 double x3, double y3)
  {    
     Line2D.Double line1 = new Line2D.Double(x0,y0,x1,y1);
     Line2D.Double line2 = new Line2D.Double(x2,y2,x3,y3);      
     return findLineSegmentIntersection(line1, line2);
  }
  
  /**
   * Compute the intersection between two line segments, or two lines
   * of infinite length.
   * 
   * @param  line1              first line segment.
   * @param  line2              second line segment.    
   * @return intersection point
   */
  public static Point2D.Double findLineSegmentIntersection (Line2D.Double line1, Line2D.Double line2)
  {  
     if(line1.intersectsLine(line2)){
         return getIntersection(line1, line2);
     }
     return null;
  }
    
  public static double[] getAngles(FloatPolygon polygon, double x0, double y0){
      int n = polygon.npoints;
      double[] angles = new double[n];
      for(int i=0; i<n; i++){
          double x1 = polygon.xpoints[i];
          double y1 = polygon.ypoints[i];          
          double a = Math.atan2(y1-y0, x1-x0);
          if(a<0) a += Math.PI*2;
          angles[i] = a;
      }      
      return angles;
  }
  
  public static double getIntevelAngle(double a1, double a2){
      double a = Math.abs(a1-a2);
      if(a>Math.PI) a = Math.PI*2-a;
      return a;
  }

  
   /**
   * Compute the area of the specfied polygon.
   * 
   * @param x  X coordinates of polygon.
   * @param y  Y coordinates of polygon.   
   * @return   Area of specified polygon.
   */
  public static double computePolygonArea (float[] x, float[] y)
  {
    int n = x.length;
    
    double area = 0.0;
    for (int i = 0; i < n - 1; i++)
      area += (x[i] * y[i+1]) - (x[i+1] * y[i]);
    area += (x[n-1] * y[0]) - (x[0] * y[n-1]);    

    area *= 0.5;

    return area;
  }

  public static double computePolygonArea (FloatPolygon polygon){
      return Math.abs(computePolygonArea(polygon.xpoints, polygon.ypoints));
  }
  
  public static double computeCircularity (double area, double perimeter){      
      return Math.PI*4*area/perimeter/perimeter;
  }
  
  public static Point2D.Double computePolygonCentroid (float[] x, float[] y)
  {
    double cx = 0.0;
    double cy = 0.0;

    int n = x.length;
    for (int i = 0; i < n - 1; i++) {
      double a = x[i] * y[i+1] - x[i+1] * y[i];
      cx += (x[i] + x[i+1]) * a;
      cy += (y[i] + y[i+1]) * a;
    }
    double a = x[n-1] * y[0] - x[0] * y[n-1];
    cx += (x[n-1] + x[0]) * a;
    cy += (y[n-1] + y[0]) * a;
      
    double area = computePolygonArea (x, y);

    cx /= 6 * area;
    cy /= 6 * area;    
    
    return new Point2D.Double(cx, cy);
  }  
  
  public static Point2D.Double computePolygonCentroid (FloatPolygon polygon){
      return computePolygonCentroid(polygon.xpoints, polygon.ypoints);
  }
  
  public static double computePolygonPerimeter (float[] x, float[] y)
  {    
    double perimiter = 0;
    int n = x.length;
    double dx = x[n-1] - x[0];
    double dy = y[n-1] - y[0];
    double dis = Math.sqrt(dx*dx+dy*dy);
    perimiter += dis;
    
    if(n>2){
        for (int i = 0; i < n - 1; i++) {
          dx = x[i] - x[i+1];
          dy = y[i] - y[i+1];
          dis = Math.sqrt(dx*dx+dy*dy);
          perimiter += dis;
        }
    }    
    
    return perimiter;
  }  
  
  public static double computePolygonPerimeter (FloatPolygon polygon){
      return computePolygonPerimeter(polygon.xpoints, polygon.ypoints);
  }
  
  public static Point2D.Double[] computePolarCoordinates(float[] x, float[] y, double x0, double y0)
  { 
    int n = x.length;
    Point2D.Double[] polar = new Point2D.Double[n];
    for (int i = 0; i < n; i++) {
        double dx = x[i] - x0;
        double dy = y[i] - y0;
        double pho = Math.sqrt(dx*dx+dy*dy);
        double theta = Math.atan2(dy, dx);
        polar[i] = new Point2D.Double(pho, theta);
    }    
    
    return polar;
  }  
  
  public static Point2D.Double[] computePolarCoordinates(FloatPolygon polygon, Point2D.Double center){
      return computePolarCoordinates(polygon.xpoints, polygon.ypoints, center.x, center.y);
  }
}
