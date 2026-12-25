/*
 * To change this license header, choose License Headers in Project Properties.
 * To change this template file, choose Tools | Templates
 * and open the template in the editor.
 */
package com.mycompany.momentmetric;

/**
 *
 * @author xiaochun
 */
public class BoundRectangle {
    public int x_min;
    public int y_min;
    public int x_max;
    public int y_max;

    public BoundRectangle(int x_min, int y_min, int x_max, int y_max) {
        this.x_min = x_min;
        this.y_min = y_min;
        this.x_max = x_max;
        this.y_max = y_max;
    }
    
    
    public BoundRectangle(BoundRectangle rect, int w, int h) {                
        this.x_min = rect.x_min;
        this.y_min = rect.y_min;
        this.x_max = rect.x_max;
        this.y_max = rect.y_max;        
        
        if(x_min<0) x_min = 0;
        if(x_max>w-1) x_max = w-1;
        if(y_min<0) y_min = 0;
        if(y_max>h-1) y_max = h-1;        
    }
}
