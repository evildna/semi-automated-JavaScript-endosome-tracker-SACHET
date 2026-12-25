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
public class AreaIntensity {
    public int area = 0;
    public double intensity = 0;

    public AreaIntensity(int area, double intensity) {
        this.area = area;
        this.intensity = intensity;
    }

    public AreaIntensity() {
    }

    public static void copyto(AreaIntensity from, AreaIntensity to) {
        to.area = from.area;
        to.intensity = from.intensity;
    }
}
