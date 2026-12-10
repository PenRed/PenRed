 
//
//
//    Copyright (C) 2023-2024 Universitat de València - UV
//    Copyright (C) 2023-2024 Universitat Politècnica de València - UPV
//    Copyright (C) 2025-2026 Vicent Giménez Alventosa
//
//    This file is part of PenRed: Parallel Engine for Radiation Energy Deposition.
//
//    PenRed is free software: you can redistribute it and/or modify
//    it under the terms of the GNU Affero General Public License as published by
//    the Free Software Foundation, either version 3 of the License, or
//    (at your option) any later version.
//
//    PenRed is distributed in the hope that it will be useful,
//    but WITHOUT ANY WARRANTY; without even the implied warranty of
//    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//    GNU Affero General Public License for more details.
//
//    You should have received a copy of the GNU Affero General Public License
//    along with PenRed.  If not, see <https://www.gnu.org/licenses/>. 
//
//    contact emails:
//
//        vicent.gimenez.alventosa@gmail.com
//        vicente.gimenez@uv.es
//    
//

#ifndef __PEN_MATH_CLASSES__
#define __PEN_MATH_CLASSES__

#include <cmath>
#include <numeric>
#include <functional>
#include <istream>
#include <string>
#include <limits>
#include <vector>
#include <array>
#include <set>
#include <sstream>
#include <type_traits>
#include <algorithm>

#include "grids.hh"

//--------------------------------
// Auxiliar structs and classes
//--------------------------------

template<class E, class T> struct container;

template<class T>
struct vector2D{
  T x,y;
    
  constexpr vector2D() : x(static_cast<T>(0)), y(static_cast<T>(0)) {}
  constexpr vector2D(T xin, T yin) : x(xin), y(yin){}
  constexpr vector2D(const vector2D<T>& v) : x(v.x), y(v.y) {}
  vector2D(vector2D<T>&&) = default;

  static inline const vector2D<T>& zero(){
    static constexpr const vector2D<T> v = vector2D<T>(static_cast<T>(0),
						       static_cast<T>(0));
    return v;
  }
  
  vector2D<T>& operator=(const vector2D<T>&) = default;
  vector2D<T>& operator=(vector2D<T>&&) = default;
  
  constexpr vector2D operator+(const vector2D& a) const{
    return vector2D(x + a.x, y + a.y);
  }
  inline vector2D& operator+=(const vector2D& a){
    x += a.x;
    y += a.y;
    return *this;
  }

  constexpr vector2D operator+(const T& a) const{
    return vector2D(x + a, y + a);
  }
  inline vector2D& operator+=(const T& a){
    x += a;
    y += a;
    return *this;
  }
  
  constexpr vector2D operator-(const vector2D& a) const{
    return vector2D(x - a.x, y - a.y);
  }
  inline vector2D& operator-=(const vector2D& a){
    x -= a.x;
    y -= a.y;
    return *this;
  }

  constexpr vector2D operator-(const T& a) const{
    return vector2D(x - a, y - a);
  }
  inline vector2D& operator-=(const T& a){
    x -= a;
    y -= a;
    return *this;
  }
  
  constexpr T operator*(const vector2D& a) const{
    return x*a.x + y*a.y;
  }

  constexpr vector2D operator*(const T& a) const{
    return vector2D(a*x, a*y);
  }

  constexpr vector2D operator/(const T& a) const{
    return vector2D(x/a, y/a);
  }
  inline vector2D& operator/=(const T& a){
    x /= a;
    y /= a;
    return *this;
  }  
    
  inline void add(const vector2D& a){
    x += a.x;
    y += a.y;
  }

  inline void add(const T& a){
    x += a;
    y += a;
  }
    
  inline void subs(const vector2D& a){
    x -= a.x;
    y -= a.y;
  }

  inline void subs(const T& a){
    x -= a;
    y -= a;
  }

  inline void pow(const unsigned a){
    x = pow(x,a);
    y = pow(y,a);
  }  
    
  constexpr T mod2() const{
    return x*x + y*y;
  }
    
  constexpr T mod() const{
    return sqrt(mod2());
  }

  constexpr T dist(const vector2D& a) const{
    return (a - *this).mod();
  }

  constexpr vector2D dir(const vector2D& a) const{
    vector2D normDir = (a - *this);
    normDir.normalize();
    return normDir;
  }
  
  inline void normalize(){
    T norm = mod();
    x /= norm;
    y /= norm;
  }

  // Linear interpolation with another vector
  constexpr vector2D<T> lerp(const vector2D<T>& v, double t) const {
    return (*this) * (1.0 - t) + v * t;
  }

  inline std::string stringify() const{
    char str[60];
    sprintf(str,"(%.5E,%.5E)",
	    static_cast<double>(x),
	    static_cast<double>(y));
    return std::string(str);
  }
  
};

template<class T>
struct vector3D{
  T x,y,z;
    
  constexpr vector3D() : x(static_cast<T>(0)), y(static_cast<T>(0)), z(static_cast<T>(0)) {}
  constexpr vector3D(T xin, T yin, T zin) : x(xin), y(yin), z(zin){}
  constexpr vector3D(const vector3D<T>& v) : x(v.x), y(v.y), z(v.z) {}
  vector3D(vector3D<T>&&) = default;

  static inline const vector3D<T>& zero(){
    static constexpr const vector3D<T> v = vector3D<T>(static_cast<T>(0),
						       static_cast<T>(0),
						       static_cast<T>(0));
    return v;
  }

  vector3D<T>& operator=(const vector3D<T>&) = default;
  vector3D<T>& operator=(vector3D<T>&&) = default;
  
  constexpr vector3D operator+(const vector3D& a) const{
    return vector3D(x + a.x, y + a.y, z + a.z);
  }
  inline vector3D& operator+=(const vector3D& a){
    x += a.x;
    y += a.y;
    z += a.z;
    return *this;
  }

  constexpr vector3D operator+(const T& a) const{
    return vector3D(x + a, y + a, z + a);
  }
  inline vector3D& operator+=(const T& a){
    x += a;
    y += a;
    z += a;
    return *this;
  }  
  
  constexpr vector3D operator-(const vector3D& a) const{
    return vector3D(x - a.x, y - a.y, z - a.z);
  }
  inline vector3D& operator-=(const vector3D& a){
    x -= a.x;
    y -= a.y;
    z -= a.z;
    return *this;
  }  

  constexpr vector3D operator-(const T& a) const{
    return vector3D(x - a, y - a, z - a);
  }
  inline vector3D& operator-=(const T& a){
    x -= a;
    y -= a;
    z -= a;
    return *this;
  }
  
  constexpr T operator*(const vector3D& a) const{
    return x*a.x + y*a.y + z*a.z;
  }

  constexpr vector3D operator*(const T& a) const{
    return vector3D(a*x, a*y, a*z);
  }

  constexpr vector3D operator/(const T& a) const{
    return vector3D(x/a, y/a, z/a);
  }
  inline vector3D& operator/=(const T& a){
    x /= a;
    y /= a;
    z /= a;
    return *this;
  }
    
  constexpr vector3D operator^(const vector3D& a) const{
    return vector3D(y*a.z - z*a.y, z*a.x - x*a.z, x*a.y - y*a.x);
  }
    
  inline void add(const vector3D& a){
    x += a.x;
    y += a.y;
    z += a.z;
  }

  inline void add(const T& a){
    x += a;
    y += a;
    z += a;
  }
    
  inline void subs(const vector3D& a){
    x -= a.x;
    y -= a.y;
    z -= a.z;
  }

  inline void subs(const T& a){
    x -= a;
    y -= a;
    z -= a;
  }

  inline void pow(const unsigned a){
    x = pow(x,a);
    y = pow(y,a);
    z = pow(z,a);
  }  

  inline void crossProd(const vector3D& a){
    const double auxX = y*a.z - z*a.y;
    const double auxY = z*a.x - x*a.z;
    z = x*a.y - y*a.x;
    x = auxX;
    y = auxY;
  }
    
  constexpr T mod2() const{
    return x*x + y*y + z*z;
  }
    
  constexpr T mod() const{
    return sqrt(mod2());
  }

  constexpr T dist(const vector3D& a) const{
    return (a - *this).mod();
  }

  constexpr vector3D dir(const vector3D& a) const{
    vector3D normDir = (a - *this);
    normDir.normalize();
    return normDir;
  }
  
  inline void normalize(){
    T norm = mod();
    x /= norm;
    y /= norm;
    z /= norm;
  }

  // Linear interpolation with another vector
  constexpr vector3D<T> lerp(const vector3D<T>& v, double t) const {
    // Clamp interpolation value
    t = std::max(static_cast<T>(0.0), std::min(static_cast<T>(1.0), t));    
    return (*this) * (1.0 - t) + v * t;
  }

  inline std::string stringify() const{
    char str[60];
    sprintf(str,"(%.5E,%.5E,%.5E)",
	    static_cast<double>(x),
	    static_cast<double>(y),
	    static_cast<double>(z));
    return std::string(str);
  }
  
};

template<class T>
struct triangle{
  
  vector3D<T> v1;
  vector3D<T> v2;
  vector3D<T> v3;

  inline T minx() const {
    return std::min(v1.x, std::min(v2.x, v3.x));
  }

  inline T miny() const {
    return std::min(v1.y, std::min(v2.y, v3.y));
  }

  inline T minz() const {
    return std::min(v1.z, std::min(v2.z, v3.z));
  }

  inline T maxx() const {
    return std::max(v1.x, std::max(v2.x, v3.x));
  }

  inline T maxy() const {
    return std::max(v1.y, std::max(v2.y, v3.y));
  }

  inline T maxz() const {
    return std::max(v1.z, std::max(v2.z, v3.z));
  }

  inline T dx() const{
    return maxx()-minx();
  }
  inline T dy() const{
    return maxy()-miny();
  }
  inline T dz() const{
    return maxz()-minz();
  }
  
  inline unsigned minxi() const{
    if(v1.x < v2.x && v1.x < v3.x)
      return 1;
    if(v2.x < v3.x)
      return 2;
    if(v3.x < v2.x)
      return 3;
    return 0;
  }
  
  inline unsigned minyi() const{
    if(v1.y < v2.y && v1.y < v3.y)
      return 1;
    if(v2.y < v3.y)
      return 2;
    if(v3.y < v2.y)
      return 3;
    return 0;
  }  
  
  inline unsigned minzi() const{
    if(v1.z < v2.z && v1.z < v3.z)
      return 1;
    if(v2.z < v3.z)
      return 2;
    if(v3.z < v2.z)
      return 3;
    return 0;
  }

  inline vector3D<T> centroid() const{
    return (v1 + v2 + v3)/static_cast<T>(3);
  }
  
  inline std::string stringify() const{
    return v1.stringify() + " " + v2.stringify() + " " + v3.stringify();
  }
};

template<class T>
struct box{

private:
  vector3D<T> min;
  vector3D<T> max;

  vector3D<T> d;  
  
public:

  box() : min(0,0,0),
	  max(1,1,1),
	  d(1,1,1)
  {}
  box(T xmin, T ymin, T zmin, T xmax, T ymax, T zmax) : min(xmin,ymin,zmin),
							max(xmax,ymax,zmax),
							d(xmax-xmin,ymax-ymin,zmax-zmin)
  {}

  box(const triangle<T>& t){
    min.x = t.minx();
    min.y = t.miny();
    min.z = t.minz();

    max.x = t.maxx();
    max.y = t.maxy();
    max.z = t.maxz();

    d.x = max.x - min.x;
    d.y = max.y - min.y;
    d.z = max.z - min.z;
  }
  
  inline bool in(const vector3D<T> &p, const T threshold) const{
    return p.x - min.x > -threshold && max.x - p.x > -threshold &&
      p.y - min.y > -threshold && max.y - p.y > -threshold &&
      p.z - min.z > -threshold && max.z - p.z > -threshold;
  }


  inline bool in(const triangle<T> &t, const T threshold) const{
    return in(t.centroid(),threshold);
  }
  /*
  inline bool in(const triangle<T> &t, const T threshold) const{

    double ds;
    bool goIn;
    vector3D<T> dir;
    double dsMax;

    if(in(t.v1,threshold) || in(t.v2,threshold) || in(t.v3,threshold))
      return true;
    
    // * v1 to v2

    // Get dir
    dir = t.v2-t.v1;
    dsMax = dir.mod();
    dir.normalize();

    //Check cross
    goIn = toIn(t.v1, dir, ds);
    if(goIn && ds - dsMax < threshold)
      return true;
    
    // * v1 to v3

    // Get dir
    dir = t.v3-t.v1;
    dsMax = dir.mod();
    dir.normalize();

    //Check cross
    goIn = toIn(t.v1, dir, ds);
    if(goIn && ds - dsMax < threshold)
      return true;

    // * v2 to v3

    // Get dir
    dir = t.v3-t.v2;
    dsMax = dir.mod();
    dir.normalize();

    //Check cross
    goIn = toIn(t.v2, dir, ds);
    if(goIn && ds - dsMax < threshold)
      return true;
    
    return false;
  }
  */
  
  inline bool in(const box<T> &b, const T threshold) const{
    return overlap(b, threshold) > static_cast<T>(0);
  }
  
  inline bool commonBoundary(const box<T> b, const T threshold) const{
    //Check if both boxes share a boundary plane
    return fabs(max.x - b.max.x) < threshold  ||
      fabs(min.x - b.min.x) < threshold ||
      fabs(max.y - b.max.y) < threshold ||
      fabs(min.y - b.min.y) < threshold ||
      fabs(max.z - b.max.z) < threshold ||
      fabs(min.z - b.min.z) < threshold;
  }

  inline T overlapx(const box<T> b) const{
    //Calculate the boxes overlap volume
    T T0 = static_cast<T>(0);
    return std::max(T0, std::min(max.x, b.max.x) - std::max(min.x, b.min.x));
  }
  inline T overlapy(const box<T> b) const{
    //Calculate the boxes overlap volume
    T T0 = static_cast<T>(0);
    return std::max(T0, std::min(max.y, b.max.y) - std::max(min.y, b.min.y));
  }
  inline T overlapz(const box<T> b) const{
    //Calculate the boxes overlap volume
    T T0 = static_cast<T>(0);
    return std::max(T0, std::min(max.z, b.max.z) - std::max(min.z, b.min.z));
  }
  
  inline T overlapVol(const box<T> b) const{
    //Calculate the boxes overlap volume
    T T0 = static_cast<T>(0);
    T xoverlap = std::max(T0, std::min(max.x, b.max.x) - std::max(min.x, b.min.x));
    T yoverlap = std::max(T0, std::min(max.y, b.max.y) - std::max(min.y, b.min.y));
    T zoverlap = std::max(T0, std::min(max.z, b.max.z) - std::max(min.z, b.min.z));
      
    return xoverlap*yoverlap*zoverlap;
  }

  inline T overlap(const box<T>& b, const T threshold) const{
    //Calculate the boxes overlap volume
    const T T0 = static_cast<T>(0);
    const T T1 = static_cast<T>(1);    
    T xoverlap = T1;
    T yoverlap = T1;
    T zoverlap = T1;

    // X
    if(b.dx() > T0 && dx() > T0){ // Both are 3D
      xoverlap = std::max(T0, std::min(max.x, b.max.x) - std::max(min.x, b.min.x));
    }
    else if(dx() > T0){ // Local is not 2D
      //Check if b is out of local bounds
      if(b.min.x - min.x < -threshold || b.max.x - max.x > threshold){
	xoverlap = T0;
      }
    }
    else if(b.dx() > T0){ // b is not 2D
      //Check if local is out of b bounds
      if(min.x - b.min.x < -threshold || max.x - b.max.x > threshold){
	xoverlap = T0;
      }
    }
    else if(fabs(minx()-b.minx()) > threshold){ // Both are 2D, check if are close enough
      return T0;
    }
      
    // Y
    if(b.dy() > T0 && dy() > T0){ // Both are 3D
      yoverlap = std::max(T0, std::min(max.y, b.max.y) - std::max(min.y, b.min.y));
    }
    else if(dy() > T0){ // Local is not 2D
      //Check if b is out of local bounds
      if(b.min.y - min.y < -threshold || b.max.y - max.y > threshold){
	yoverlap = T0;
      }
    }
    else if(b.dy() > T0){ // b is not 2D
      //Check if local is out of b bounds
      if(min.y - b.min.y < -threshold || max.y - b.max.y > threshold){
	yoverlap = T0;
      }
    }
    else if(fabs(miny()-b.miny()) > threshold){ // Both are 2D, check if are close enough
      return T0;
    }
    
    // Z
    if(b.dz() > T0 && dz() > T0){ // Both are 3D
      zoverlap = std::max(T0, std::min(max.z, b.max.z) - std::max(min.z, b.min.z));
    }
    else if(dz() > T0){ // Local is not 2D
      //Check if b is out of local bounds
      if(b.min.z - min.z < -threshold || b.max.z - max.z > threshold){
	zoverlap = T0;
      }
    }
    else if(b.dz() > T0){ // b is not 2D
      //Check if local is out of b bounds
      if(min.z - b.min.z < -threshold || max.z - b.max.z > threshold){
	zoverlap = T0;
      }
    }
    else if(fabs(minz()-b.minz()) > threshold){ // Both are 2D, check if are close enough
      return T0;
    }
      
    return xoverlap*yoverlap*zoverlap;
  }
  
  inline double overlapfact(const box<T>& b, const T threshold) const{

    T o = overlap(b,threshold);
    T maxAV = std::max(volume(),area());
    T maxAVb = std::max(b.volume(),b.area());
    return static_cast<double>(o)/static_cast<double>(std::min(maxAV,maxAVb));
    
  }
  
  inline T volume() const{ return d.x*d.y*d.z; }

  inline T areax() const{ return d.y*d.z; }
  inline T areay() const{ return d.x*d.z; }
  inline T areaz() const{ return d.x*d.y; }
  inline T area() const{ return std::max(areax(),std::max(areay(),areaz())); }

  
  inline vector3D<T> minv() const {return min;}
  inline T minx() const {return min.x;}
  inline T miny() const {return min.y;}
  inline T minz() const {return min.z;}

  inline vector3D<T> maxv() const {return max;}
  inline T maxx() const {return max.x;}
  inline T maxy() const {return max.y;}
  inline T maxz() const {return max.z;}
  
  inline T dx() const {return d.x;}
  inline T dy() const {return d.y;}
  inline T dz() const {return d.z;}

  inline void set(const T xmin, const T ymin, const T zmin,
		  const T xmax, const T ymax, const T zmax){
    min = vector3D<double>(xmin,ymin,zmin);
    max = vector3D<double>(xmax,ymax,zmax);
    d = max-min;
  }

  inline void set(const vector3D<T>& v){
    min.x = v.x;
    min.y = v.y;
    min.z = v.z;
    
    max.x = v.x;
    max.y = v.y;
    max.z = v.z;
    
    d.x = static_cast<T>(0.0);
    d.y = static_cast<T>(0.0);
    d.z = static_cast<T>(0.0);
  }
  
  inline void set(const triangle<T>& t){
    min.x = t.minx();
    min.y = t.miny();
    min.z = t.minz();
    
    max.x = t.maxx();
    max.y = t.maxy();
    max.z = t.maxz();
    
    d.x = max.x - min.x;
    d.y = max.y - min.y;
    d.z = max.z - min.z;
  }
  
  inline void set(const box& newBox){
    min = newBox.min;
    max = newBox.max;
    d = max-min;
  }

  inline void setX(const T xmin, const T xmax){
    min.x = xmin; max.x = xmax;
    d.x = max.x-min.x;
  }

  inline void setY(const T ymin, const T ymax){
    min.y = ymin; max.y = ymax;
    d.y = max.y-min.y;
  }

  inline void setZ(const T zmin, const T zmax){
    min.z = zmin; max.z = zmax;
    d.z = max.z-min.z;
  }
  
  inline bool toIn(const double x, 
		   const double y, 
		   const double z,
		   const double u,
		   const double v, 
		   const double w,
		   double& ds) const{
    
    //Check if the particle reaches the mesh in
    //each axis
    double dsxIn, dsyIn, dszIn;
    double dsxOut, dsyOut, dszOut;
    if(moveIn(x - min.x, u, dsxIn, dsxOut, d.x) &&
       moveIn(y - min.y, v, dsyIn, dsyOut, d.y) &&
       moveIn(z - min.z, w, dszIn, dszOut, d.z)){
      


      //Move the particle the required distance to reach
      //geometry mesh on all axis.
      double ds2allIn = std::max(std::max(dsxIn,dsyIn),dszIn);
      //Check if the particle go out of the mesh when this distance is traveled
      if(ds2allIn > 0.0){
        double ds2someOut = std::min(std::min(dsxOut,dsyOut),dszOut);
        if(ds2allIn >= ds2someOut){
          return false;
        }
      }

      ds = ds2allIn;

      return true;
    }
    return false;

  }
  
  inline bool toIn(const vector3D<T> p,
		   const vector3D<T> dir,
		   double& ds) const{
    return toIn(p.x, p.y, p.z, dir.x, dir.y, dir.z, ds);
  }

  static inline bool moveIn(const double pos,
                            const double dir,
                            double& ds2in,
                            double& ds2out,
                            const double max){

    //Check if a particle at position 'pos' and direction 'dir'
    //is in the geometry limits or will enter to it.  
      
    // This function asumes that geometry is in the interval [0,max)
    // Also, stores in 'ds2in' and 'ds2out' the distance to enter and exit the region
    
    const double inf = 1.0e35;
    const double eps = 1.0e-8;

    if(std::signbit(pos)){ //The position is negative

      if(std::signbit(dir)){ //The direction is negative too, can't reach the mesh
        return false;
      }

      if(dir == 0.0){
	//Particle is not moving on this axis, so never will reaches the mesh
	return false;
      }

      //The direction is positive
      ds2in  = eps-pos/dir; //Distance to travel to reach the origin (0)
      ds2out = (max-pos)/dir-eps; //Distance to travel to reach the "max"

      return true;

    }else{

      //The position is positive
      if(pos >= max){ //It is outside the region

        if(!std::signbit(dir)){ //The direction is positive too, can't reach the mesh
          return false;
        }

        if(dir == 0.0){
	  //Particle is not moving on this axis, so never reaches the mesh
	  return false;
        }

        //The direction is negative
        ds2in  = (max-pos)/dir+eps; //Distance to travel to reach the "max"
        ds2out = pos/(-dir)-eps; //Distance to travel to reach the origin (0)

        return true;

      } else {
        //It is inside the region
        ds2in = 0.0;

        if(dir == 0.0){
	  //Particle is not moving on this axis, so never will escape the limits
	  ds2out = inf;
        }else if(std::signbit(dir)){ //Negative direction
          ds2out = pos/(-dir)-eps;
        }else{ //Positive direction
          ds2out = (max-pos)/dir-eps;
        }

        return true;
      }

    }

    /*
      if(std::signbit(pos) || pos >= max){
      // position component is out of geometry,
      // check if is moving to it
      if(dir == 0.0){
      //Particle is not moving on this axis, so never will reaches the mesh
      return false;
      }

      if(std::signbit(dir) == std::signbit(pos)){
      //Particle is moving away from geometry
      return false;	
      }

      //Particle will reach the geometry
      if(std::signbit(dir)){
      //Is moving on negative direction
      ds2in  = (max-pos)/dir+eps;
      ds2out = pos/fabs(dir)-eps;
      }
      else{
      //Particle is moving on positive direction
      ds2in  = fabs(pos)/dir+eps;
      ds2out = (max-pos)/dir-eps;
      }
      return true;
      }
      ds2in = 0.0;
      if(dir == 0.0){
      ds2out = inf;
      return true;
      }

      if(std::signbit(dir)){
      //Negative direction
      ds2out = pos/fabs(dir)-eps;
      }
      else{
      //Positive direction
      ds2out = (max-pos)/dir-eps;
      }
      return true; //Particle is in geometry limits
    */
  }

  inline void enlarge(const vector3D<T> p){
    if(p.x < min.x) {min.x = p.x; d.x = max.x - min.x;}
    else if(p.x > max.x) {max.x = p.x; d.x = max.x - min.x;}

    if(p.y < min.y) {min.y = p.y; d.y = max.y - min.y;}
    else if(p.y > max.y) {max.y = p.y; d.y = max.y - min.y;}

    if(p.z < min.z) {min.z = p.z; d.z = max.z - min.z;}
    else if(p.z > max.z) {max.z = p.z; d.z = max.z - min.z;}
  }

  inline void enlarge(const triangle<T> t){
    enlarge(t.v1);
    enlarge(t.v2);
    enlarge(t.v3);
  }

  inline void enlarge(const box<T> b){
    enlarge(b.min);
    enlarge(b.max);
  }

  inline void enlarge(const T e){
    min.subs(e);
    max.add(e);
    d = max - min;
  }  
  
  inline std::string stringify() const{
    return min.stringify() + " - " + max.stringify();
  }
};

template<class E, class T>
struct container : public box<T>{

  std::vector<E> elements;

  container(T xmin, T ymin, T zmin,
	    T xmax, T ymax, T zmax) : box<T>(xmin,ymin,zmin,
					     xmax,ymax,zmax)
  {}
  container(const E& e) : box<T>(e)
  {}
  container(const box<T>& b) : box<T>(b)
  {}

  inline size_t nElements() const {return elements.size();}

  inline void fit(const T threshold){
    if(elements.size() > 0){
      this->set(elements[0]);
      for(size_t i = 1; i < nElements(); ++i)
	this->enlarge(elements[i]);
      this->enlarge(threshold);
    }
  }

  static size_t split(const unsigned n,
		      const unsigned index2Split,
		      const unsigned meanElements,
		      const T threshold,
		      std::vector<container<E,T>>& regions){

    const T sizeX = regions[index2Split].box<T>::dx()/static_cast<T>(n);
    const T sizeY = regions[index2Split].box<T>::dy()/static_cast<T>(n);
    const T sizeZ = regions[index2Split].box<T>::dz()/static_cast<T>(n);

    const T ox = regions[index2Split].box<T>::minx();
    const T oy = regions[index2Split].box<T>::miny();
    const T oz = regions[index2Split].box<T>::minz();
    
    std::vector<E> elementsCopy(regions[index2Split].elements);

    size_t origReg = regions.size(); 

    //Saves the number of performed splits
    unsigned nSplit = 0;
    //Saves remaining elements to store
    size_t remaining = regions[index2Split].nElements();

    //Create subregions
    for(unsigned k = 0; k < n; ++k){
      T zmin = oz + static_cast<T>(k)*sizeZ;
      T zmax = oz + static_cast<T>(k+1)*sizeZ;
      for(unsigned j = 0; j < n; ++j){
	T ymin = oy + static_cast<T>(j)*sizeY;
	T ymax = oy + static_cast<T>(j+1)*sizeY;
	for(unsigned i = 0; i < n; ++i){
	  T xmin = ox + static_cast<T>(i)*sizeX;
	  T xmax = ox + static_cast<T>(i+1)*sizeX;

	  //Initiate a region with init boundaries
	  container region(xmin, ymin, zmin, xmax, ymax, zmax);
	  //Create a box to store extended boundaries
	  box<T> finalRegionBox;

	  //Iterate over all unassigned elements
	  size_t next = 0;
	  while(next < remaining){

	    //Check if the element is inside this region
	    if(region.in(elementsCopy[next],threshold)){

	      //Enlarge the final region if required
	      if(region.nElements() == 0){
		finalRegionBox.set(elementsCopy[next]);
	      }else{
		finalRegionBox.enlarge(elementsCopy[next]);
	      }
	      
	      //Save this element in the region
	      region.elements.push_back(elementsCopy[next]);
	      elementsCopy[next] = elementsCopy[--remaining];

	    }else{
	      ++next;
	    }
	  }

	  //Check if there is some remaining element
	  if(remaining == 0){
	    //Check if the region has been split
	    if(nSplit == 0){
	      //It is not possible to split this region
	      return 0;
	    }
	  }
	  
	  //Once all elements in region have been assigned,
	  //set the final region box
	  region.set(finalRegionBox);
	  //Enlarge the region to avoid rounelementsding errors
	  region.enlarge(threshold);
	  
	  //Ensure that the region contains at least one element
	  if(region.nElements() > 0){

	    //Increase the number of divisions, although the
	    //new region could be merged with another one
	    ++nSplit;

	    //Check if the region has a low number of elements
	    if(region.nElements() < meanElements){
	      //Check if can be combined with some previous region to get a
	      //number of trinagles closer to the expected

	      double maxOverlapFact = 0.0;
	      unsigned maxOverlapReg = regions.size();
	      for(unsigned ireg = 0; ireg < regions.size(); ++ireg){		
		if(index2Split == ireg)
		  continue;
		//Check if this region can include more elements
		if(regions[ireg].nElements() + region.nElements() > 2.0*meanElements)
		  continue;
		//Check if both regions overlap
		double overlapFact = region.overlapfact(regions[ireg],threshold);
		if(overlapFact > maxOverlapFact){
		  maxOverlapFact = overlapFact;
		  maxOverlapReg = ireg;
		}
	      }
	      
	      //Check if some overlaping region has been found
	      if(maxOverlapReg < regions.size()){
		
		//Merge both regions
		container<E,T>& region2merge = regions[maxOverlapReg];

		//Enlarge the region to fit both regions
		region2merge.enlarge(finalRegionBox);

		//Reserve capacity for new elements
		const size_t newCap =
		  region2merge.nElements() + region.nElements();
		region2merge.elements.reserve(newCap);

		//Copy elements to the max overlaping region
		for(const E& t : region.elements){
		  region2merge.elements.push_back(t);
		}
	      }
	      else{
		//Save a new region
		regions.push_back(region);
	      }
	    }else{

	      //Check if this region intersects with another one
	      double maxOverlapFact = 0.0;
	      unsigned maxOverlapReg = regions.size();
	      for(unsigned ireg = 0; ireg < regions.size(); ++ireg){		
		if(index2Split == ireg)
		  continue;
		//Check if this region can include more elements
		if(regions[ireg].nElements() + region.nElements() > 2.0*meanElements)
		  continue;
		//Check if both regions overlap
		double overlapFact = region.overlapfact(regions[ireg],threshold);
		if(overlapFact > maxOverlapFact){
		  maxOverlapFact = overlapFact;
		  maxOverlapReg = ireg;
		}
	      }
	      
	      if(maxOverlapFact > 0.8){
		
		//Merge both regions
		container<E,T>& region2merge = regions[maxOverlapReg];

		//Enlarge the region to fit both regions
		region2merge.enlarge(finalRegionBox);

		//Reserve capacity for new elements
		const size_t newCap =
		  region2merge.nElements() + region.nElements();
		region2merge.elements.reserve(newCap);

		//Copy elements to the max overlaping region
		for(const E& t : region.elements){
		  region2merge.elements.push_back(t);
		}
	      }else{
		//Save a new region
		regions.push_back(region);
	      }
	    }
	  }	  
	}
      }
    }

    if(remaining != 0){

      printf("\n");
      for(size_t ir = origReg; ir < regions.size(); ++ir){
	printf("\n");
	printf("Region: %s\n", regions[ir].stringify().c_str());	
	for(size_t i = 0; i < remaining; ++i){
	  printf("%s: %s\n",
		 regions[index2Split].elements[i].stringify().c_str(),
		 regions[ir].in(elementsCopy[i],threshold) ? "in" : "out");
	}
      }
      printf("\n");

      
      char errmsg[200];
      sprintf(errmsg,"container:split: Error: %lu/%lu elements "
	      "out of defined regions.\n",
	      static_cast<unsigned long>(remaining),
	      static_cast<unsigned long>(regions[index2Split].elements.size()));
      throw std::runtime_error(errmsg); 
    }

    if(nSplit > 0){
      //The container has been split, remove the original one to avoid duplicating elements
      regions.erase(regions.begin() + index2Split);
    }

    return nSplit;
  }


  static void splitUntil(const unsigned meanElements,
			 const T threshold,
			 std::vector<container<E,T>>& containers,
			 const size_t limit) {

    size_t initElements = 0;
    for(const auto& continer: containers){
      initElements += continer.nElements();
    }
    
    //Maximum achieved containers
    size_t maxContainers = 1;
    //Number of iterations with a number of containers
    //under the maximum achieved (maxContainers)
    size_t nIterUnderMaxContainers = 0;
    while(containers.size() < limit){

      bool splitDone = false;
      size_t iCont = 0;
      size_t nCont = containers.size();
      while(iCont < nCont){
	if(containers[iCont].nElements() > 1.5*meanElements){
	  
	  //Divide the container region and add them
	  size_t nDivisions = split(2,iCont,meanElements,
				    threshold,
				    containers);
	  if(nDivisions == 0){
	    nDivisions = split(5,iCont,meanElements,
			       threshold,
			       containers);
	  }

	  if(nDivisions > 0){
	    splitDone = true;
	    --nCont;	    
	  }else{	    
	    ++iCont;
	  }
	}else{	    
	  ++iCont;
	}
      }
      //Check if some split has been done
      if(!splitDone){
	//No more containers required, break the loop
	break;
      }

      //Check if the number of containers has reached a new maximum
      if(containers.size() > maxContainers){
	maxContainers = containers.size();
	nIterUnderMaxContainers = 0;
      }else{
	//Check if the number of iterations under the maximum number
	//of containers is greater than 100
	if(nIterUnderMaxContainers >= 100){
	  //Is in a infinite loop, break it
	  break;
	}
	//Increase the iteration counter
	++nIterUnderMaxContainers;
      }
    }

    //Check the integrity of the split process
    size_t finalElements = 0;
    for(const auto& continer: containers){
      finalElements += continer.nElements();
    }
    if(finalElements != initElements){
      printf("splitUntil: Error: Elements lost on container split: "
	     "      Expected elements : %lu\n"
	     "      Final elements    : %lu\n"
	     " Please, report this issue.\n",
	     static_cast<unsigned long>(initElements),
	     static_cast<unsigned long>(finalElements));
      fflush(stdout);
      throw std::range_error("Lost elements on container split");      
    }

      
  }

};

//Define structures to save measures
namespace penred{

  template<class T>
  struct Quaternion {
    T w, x, y, z;

    // Default constructor (identity quaternion)
    constexpr Quaternion() : w(1), x(0), y(0), z(0) {}

    // Component-wise constructor
    constexpr Quaternion(const T wIn, const T xIn, const T yIn, const T zIn) :
      w(wIn), x(xIn), y(yIn), z(zIn) {}

    // Axis-angle constructor (angle in radians, axis can be non-normalized)
    Quaternion(const std::array<T, 3>& axis, const T angle) {
      T norm = std::sqrt(axis[0]*axis[0] + axis[1]*axis[1] + axis[2]*axis[2]);
      if (norm < 1e-8) {
        // Create identity if axis is zero vector
        w = 1.0;
	x = y = z = 0;
      }
      else{
	T halfAngle = angle * 0.5;
	T s = std::sin(halfAngle) / norm;

	w = std::cos(halfAngle);
	x = axis[0] * s;
	y = axis[1] * s;
	z = axis[2] * s;
      }
    }
    Quaternion(const vector3D<T>& axis, const T angle) {
      T norm = axis.mod();
      if (norm < 1e-8) {
        // Create identity if axis is zero vector
        w = 1.0;
	x = y = z = 0;
      }
      T halfAngle = angle * 0.5;
      T s = std::sin(halfAngle) / norm;

      w = std::cos(halfAngle);
      x = axis.x * s;
      y = axis.y * s;
      z = axis.z * s;
    }

    static inline const Quaternion<T>& identity(){
      static constexpr const Quaternion<T> i;
      return i;
    }
    
    // Quaternion multiplication (composition)
    inline Quaternion<T> operator*(const Quaternion<T>& q) const {
      return Quaternion(w*q.w - x*q.x - y*q.y - z*q.z,
			w*q.x + x*q.w + y*q.z - z*q.y,
			w*q.y - x*q.z + y*q.w + z*q.x,
			w*q.z + x*q.y - y*q.x + z*q.w);
    }

    inline bool operator==(const Quaternion<T>& q) const {
      return w == q.w && x == q.x && y == q.y && z == q.z;
    }

    // Conjugate
    inline Quaternion<T> conjugate() const {
      return Quaternion<T>(w, -x, -y, -z);
    }

    // Normalize
    inline Quaternion<T> normalized() const {
      T norm = std::sqrt(w*w + x*x + y*y + z*z);
      return Quaternion<T>(w/norm, x/norm, y/norm, z/norm);
    }
    inline void normalize() {
      T norm = std::sqrt(w*w + x*x + y*y + z*z);
      w /= norm;
      x /= norm;
      y /= norm;
      z /= norm;
    }

    // Rotate a vector (3D)
    inline void rotate(std::array<T, 3>& v) const {
      Quaternion<T> qv(0, v[0], v[1], v[2]);
      Quaternion<T> result = (*this) * qv * this->conjugate();
      v[0] = result.x;
      v[1] = result.y;
      v[2] = result.z;
    }
    inline void rotate(T(&v)[3]) const {
      Quaternion<T> qv(0, v[0], v[1], v[2]);
      Quaternion<T> result = (*this) * qv * this->conjugate();
      v[0] = result.x;
      v[1] = result.y;
      v[2] = result.z;
    }
    inline void rotate(vector3D<T>& v) const {
      Quaternion<T> qv(0, v.x, v.y, v.z);
      Quaternion<T> result = (*this) * qv * this->conjugate();
      v.x = result.x;
      v.y = result.y;
      v.z = result.z;
    }

    // Extract angle (in radians) and axis
    inline void toAxisAngle(vector3D<T>& axis, T& angle) const {
      Quaternion<T> q = this->normalized();
      angle = 2.0 * std::acos(q.w);
      T s = std::sqrt(1 - q.w*q.w);
      if (s < 1.0e-8) {
	axis = vector3D<T>(0, 0, 1); //Set Z as default direction
      } else {
	axis = vector3D<T>(q.x/s, q.y/s, q.z/s);
      }
    }

    // Spherical linear interpolation (SLERP)
    Quaternion<T> slerp(const Quaternion<T>& to, double t) const {

      // Clamp interpolation value
      t = std::max(static_cast<T>(0.0), std::min(static_cast<T>(1.0), t));
      
      T dot = w*to.w + x*to.x + y*to.y + z*to.z;

      Quaternion<T> to1 = to;
      if (dot < 0.0) {
	dot = -dot;
	to1.w = -to1.w; to1.x = -to1.x; to1.y = -to1.y; to1.z = -to1.z;
      }

      constexpr const T DOT_THRESHOLD = 0.9995;
      if (dot > DOT_THRESHOLD) {
	// If the quaternions are very close, use linear interpolation and normalize the result.
	Quaternion<T> result(w + t * (to1.w - w),
			     x + t * (to1.x - x),
			     y + t * (to1.y - y),
			     z + t * (to1.z - z));
	return result.normalized();
      }

      double theta0 = std::acos(dot);        // angle between input quaternions
      double theta = theta0 * t;             // angle between this and result
      double sinTheta = std::sin(theta);
      double sinTheta0 = std::sin(theta0);

      double s0 = std::cos(theta) - dot * sinTheta / sinTheta0;
      double s1 = sinTheta / sinTheta0;

      return Quaternion<T>((w * s0) + (to1.w * s1),
			   (x * s0) + (to1.x * s1),
			   (y * s0) + (to1.y * s1),
			   (z * s0) + (to1.z * s1));
    }

    inline std::string stringify() const{
      char str[100];
      sprintf(str,"(%.5E,%.5E,%.5E,%.5E)",
	      static_cast<double>(w),
	      static_cast<double>(x),
	      static_cast<double>(y),
	      static_cast<double>(z));
      return std::string(str);
    }
  };

  namespace interpolation{

    enum errors{
      SUCCESS = 0,
      DIMENSION_MISMATCH = 1,
      NOT_ENOUGH_DATA_POINTS = 2,
      UNORDERED_DATA = 3,
    };

    constexpr const char* errorToString( const unsigned i ){
      switch(i){
      case SUCCESS: return "Success";
      case DIMENSION_MISMATCH: return "Dimensions mismatch";
      case NOT_ENOUGH_DATA_POINTS: return "Not enough data points";
      case UNORDERED_DATA: return "Unordered data";
      default: return "Unknown error";
      };
    }    

    template<class T>
    struct CubicSpline {
      
      struct Coefficients{
        double A,B,C,D; // P(dx) = A + B*dx + C*dx^2 + D*dx^3
      };

    private:
      std::vector<double> x;
      std::vector<Coefficients> coef;
      
    public:
      
      CubicSpline() = default;

      inline const std::vector<double>& readX() const { return x; }
      inline bool initialized() const noexcept { return !coef.empty(); }
      inline void clear() noexcept {
        x.clear();
        coef.clear();
      }      

      /**
       * @brief Constructs a cubic spline with specified boundary second derivatives.
       * 
       * @tparam CType Data type of X coordinates.
       * @param X Vector of strictly increasing grid coordinates (N >= 4).
       * @param Y Vector of corresponding function values.
       * @param S1 Second derivative at lower boundary X[0] (default = 0 for Natural Spline).
       * @param SN Second derivative at upper boundary X[N-1] (default = 0 for Natural Spline).
       * @return SUCCESS (0), or error code (DIMENSION_MISMATCH, NOT_ENOUGH_DATA_POINTS, UNORDERED_DATA).
       */      
      template<class CType>
      int init(const std::vector<CType>& X, const std::vector<T>& Y,
               const double S1 = 0.0, const double SN = 0.0) {

        
        if (X.size() != Y.size()) return DIMENSION_MISMATCH;
        if (X.size() < 4) return NOT_ENOUGH_DATA_POINTS;

        const size_t N = X.size();
        const size_t N1 = N - 1;
        const size_t N2 = N - 2;

        std::vector<double> A(N1); // Interval widths h_i
        std::vector<double> B(N2); // Matrix main diagonal
        std::vector<double> D(N);  // RHS / Second derivatives sigma_i

        for (size_t i = 0; i < N1; ++i) {
          A[i] = static_cast<double>(X[i + 1] - X[i]);
          if (A[i] <= 0.0) {
            clear();
            return UNORDERED_DATA;
          }
          D[i] = static_cast<double>(Y[i + 1] - Y[i]) / A[i];
        }

        for (size_t i = 0; i < N2; ++i) {
          B[i] = 2.0 * (A[i] + A[i + 1]);
          size_t K = N1 - i;
          D[K - 1] = 6.0 * (D[K - 1] - D[K - 2]);
        }

        D[1] -= A[0] * S1;
        D[N1 - 1] -= A[N1 - 1] * SN;

        // Tridiagonal solve
        for (size_t i = 1; i < N2; ++i) {
          double R = A[i] / B[i - 1];
          B[i] -= R * A[i];
          D[i + 1] -= R * D[i];
        }

        D[N1 - 1] /= B[N2 - 1];
        for (size_t i = 1; i < N2; ++i) {
          size_t K = N1 - i;
          D[K - 1] = (D[K - 1] - A[K - 1] * D[K]) / B[K - 2];
        }

        D[0] = S1;
        D[N - 1] = SN;

        // Store local relative coefficients
        x.assign(X.begin(), X.end());
        coef.resize(N1);

        for (size_t i = 0; i < N1; ++i) {
          const double h = A[i];
          const double sigi = D[i];
          const double sigi1 = D[i + 1];

          coef[i].A = static_cast<double>(Y[i]);
          coef[i].B = (static_cast<double>(Y[i + 1] - Y[i])) / h - (h / 6.0) * (sigi1 + 2.0 * sigi);
          coef[i].C = sigi / 2.0;
          coef[i].D = (sigi1 - sigi) / (6.0 * h);
        }

        return SUCCESS;
      }

      inline size_t findInterval(const double xVal) const noexcept {
        if (xVal <= x[0]) return 0;
        if (xVal >= x.back()) return x.size() - 2;

        auto it = std::upper_bound(x.begin(), x.end(), xVal);
        return static_cast<size_t>(std::distance(x.begin(), it) - 1);
      }

      inline T evaluate(const double xVal) const {
        if (x.empty()) return static_cast<T>(0);

        const size_t i = findInterval(xVal);
        const double dx = xVal - x[i];
        const Coefficients& c = coef[i];

        const double val = c.A + dx * (c.B + dx * (c.C + dx * c.D));
        return static_cast<T>(val);
      }

      // Evaluate multiple points
      std::vector<T> evaluate(const std::vector<double>& xVals) const {
        std::vector<T> result(xVals.size());
        for (size_t i = 0; i < xVals.size(); ++i) {
          result[i] = evaluate(xVals[i]);
        }
        return result;
      }

      //Evaluate first derivative
      inline T derivative(const double xVal) const {
        if(coef.empty()) return static_cast<T>(0);

        const size_t i = findInterval(xVal);
        const double dx = xVal - x[i];
        const Coefficients& c = coef[i];

        const double deriv = c.B + dx * (2.0 * c.C  + dx * 3.0 * c.D );
        
        return static_cast<T>(deriv);
      }

      //Evaluate second derivative
      inline T derivative2(const double xVal) const {
        if(coef.empty()) return static_cast<T>(0);

        const size_t i = findInterval(xVal);
        const double dx = xVal - x[i];
        const Coefficients& c = coef[i];

        const double deriv2 = 2.0 * c.C + dx * 6.0 * c.D;
        
        return static_cast<T>(deriv2);
      }
    };

    template<class T>
    struct BicubicSpline {

    private:
      std::vector<double> x;
      std::vector<double> y;

      std::vector<CubicSpline<T>> rowSplines;

    public:

      BicubicSpline() = default;

      template<class CType>
      int init(const std::vector<CType>& xIn,
               const std::vector<CType>& yIn,
               const std::vector<T>& values){

        if(xIn.size() < 4 || yIn.size() < 4)
          return NOT_ENOUGH_DATA_POINTS;
        if(xIn.size() * yIn.size() != values.size())
          return DIMENSION_MISMATCH;

        //Copy data
        x = xIn;
        y = yIn;

        //Create splines for each row
        rowSplines.resize(y.size());
        const size_t nx = x.size();
        for(size_t j = 0; j < y.size(); ++j){
          std::vector<T> rowValues(values.begin() + j*nx, values.begin() + (j+1)*nx);
          int err = rowSplines[j].init(x, rowValues);
          if(err != SUCCESS){
            clear();
            return err;
          }
        }
        return SUCCESS;
      }

      /**
       * @brief Evaluates the 2D tensor-product cubic spline at (xVal, yVal).
       * 
       * @param xVal Target X coordinate.
       * @param yVal Target Y coordinate.
       * @return Interpolated value T at (xVal, yVal).
       */
      inline T evaluate(const double xVal, const double yVal) const {
        if(x.size() == 0) return static_cast<T>(0);

        //Get interpolated values in Y axis
        std::vector<T> yProfile(y.size());
        for(size_t j = 0; j < y.size(); ++j){
          yProfile[j] = rowSplines[j].evaluate(xVal);
        }

        //Build a spline for Y profile and evaluate it
        CubicSpline<T> ySpline;
        ySpline.init(y,yProfile);
        return ySpline.evaluate(yVal);
      }

      std::vector<T> evaluateGrid(const std::vector<double>& xVals, const std::vector<double>& yVals) const {

        if(xVals.size() == 0 || yVals.size() == 0)
          return std::vector<T>();

        std::vector<T> results(xVals.size()*yVals.size());
        for(size_t i = 0; i < xVals.size(); ++i){
          const double xVal = xVals[i];

          //Build the Y profile for each X value
          std::vector<T> yProfile(y.size());
          for(size_t j = 0; j < y.size(); ++j){
            yProfile[j] = rowSplines[j].evaluate(xVal);
          }

          //Build cubic splines from the profile
          CubicSpline<T> ySpline;
          ySpline.init(y, yProfile);
          
          for(size_t j = 0; j < yVals.size(); ++j){
            results[j*xVals.size() + i] = ySpline.evaluate(yVals[j]);
          }
        }
        return results;
      }

      inline void clear() {
        x.clear();
        y.clear();
        rowSplines.clear();
      }
    };

    template<class T>
    struct TensorProductSpline {
      // Axes and positions follow results dimension order. Flattened values
      // use axis 0 as the fastest-changing dimension.

    private:
      std::vector<std::vector<double>> axes;
      std::vector<T> values;
      std::vector<size_t> axisSizes;

      T evaluateReduced(const std::vector<T>& currentValues,
                        const size_t axis,
                        const std::vector<double>& position) const {
        if(axis == axes.size())
          return currentValues.front();

        const size_t axisSize = axisSizes[axis];
        const size_t profileCount = currentValues.size() / axisSize;
        std::vector<T> reducedValues(profileCount);

        for(size_t profile = 0; profile < profileCount; ++profile) {
          std::vector<T> profileValues(
            currentValues.begin() + profile * axisSize,
            currentValues.begin() + (profile + 1) * axisSize);
          CubicSpline<T> spline;
          spline.init(axes[axis], profileValues);
          reducedValues[profile] = spline.evaluate(position[axis]);
        }

        return evaluateReduced(reducedValues, axis + 1, position);
      }

    public:
      TensorProductSpline() = default;

      inline bool initialized() const noexcept {
        return !axes.empty() && !values.empty();
      }

      inline void clear() noexcept {
        axes.clear();
        values.clear();
        axisSizes.clear();
      }

      template<class CType>
      int init(const std::vector<std::vector<CType>>& axesIn,
               const std::vector<T>& valuesIn) {
        clear();
        if(axesIn.empty())
          return DIMENSION_MISMATCH;

        size_t expectedValues = 1;
        axes.resize(axesIn.size());
        axisSizes.resize(axesIn.size());
        for(size_t axis = 0; axis < axesIn.size(); ++axis) {
          if(axesIn[axis].size() < 4)
            return NOT_ENOUGH_DATA_POINTS;

          axes[axis].assign(axesIn[axis].begin(), axesIn[axis].end());
          axisSizes[axis] = axes[axis].size();
          expectedValues *= axisSizes[axis];

          for(size_t i = 1; i < axes[axis].size(); ++i) {
            if(axes[axis][i] <= axes[axis][i - 1]) {
              clear();
              return UNORDERED_DATA;
            }
          }
        }

        if(expectedValues != valuesIn.size()) {
          clear();
          return DIMENSION_MISMATCH;
        }

        values = valuesIn;
        return SUCCESS;
      }

      T evaluate(const std::vector<double>& position) const {
        if(!initialized() || position.size() != axes.size())
          return static_cast<T>(0);
        return evaluateReduced(values, 0, position);
      }

      std::vector<T> evaluateGrid(
        const std::vector<std::vector<double>>& queryAxes) const {
        if(!initialized() || queryAxes.size() != axes.size())
          return std::vector<T>();
        for(const auto& queryAxis : queryAxes) {
          if(queryAxis.empty())
            return std::vector<T>();
        }

        size_t resultSize = 1;
        for(const auto& queryAxis : queryAxes)
          resultSize *= queryAxis.size();

        std::vector<T> result(resultSize);
        std::vector<size_t> queryIndexes(queryAxes.size(), 0);
        std::vector<double> position(queryAxes.size());
        for(size_t resultIndex = 0; resultIndex < resultSize; ++resultIndex) {
          for(size_t axis = 0; axis < queryAxes.size(); ++axis)
            position[axis] = queryAxes[axis][queryIndexes[axis]];
          result[resultIndex] = evaluate(position);

          for(size_t axis = 0; axis < queryAxes.size(); ++axis) {
            ++queryIndexes[axis];
            if(queryIndexes[axis] < queryAxes[axis].size())
              break;
            queryIndexes[axis] = 0;
          }
        }
        return result;
      }

      const std::vector<std::vector<double>>& readAxes() const {
        return axes;
      }
    };
    
  } //namespace interpolation
  
  namespace measurements{

      enum errors{
	SUCCESS = 0,
	DIMENSION_NOT_FOUND,
	DIMENSION_MISMATCH,
	DIMENSION_OUT_OF_RANGE,
	DIMENSION_REPEATED,
	EFFECTIVE_DIMENSIONS_MISMATCH,
	NUMBER_OF_BINS_NOT_FOUND,
	MIN_BIN_GREATER_THAN_MAX,
	BIN_OUT_OF_RANGE,
	INVALID_NUMBER_OF_BINS,
	LIMITS_NOT_FOUND,
	INVALID_LIMITS,
	SIGMA_NOT_FOUND,
	DATA_NOT_FOUND,
	CORRUPTED_DATA,
    NEGATIVE_BIN_VALUE,
      };

    constexpr const char* errorToString( const unsigned i ){
      switch(i){
      case SUCCESS: return "Success";
      case DIMENSION_NOT_FOUND: return "Dimension not found";
      case DIMENSION_MISMATCH: return "Dimensions mismatch";
      case DIMENSION_OUT_OF_RANGE: return "Dimension is out of range";
      case DIMENSION_REPEATED: return "Dimension repeated";
      case EFFECTIVE_DIMENSIONS_MISMATCH: return "Effective dimensions mismatch";
      case NUMBER_OF_BINS_NOT_FOUND: return "Number of bins not found";
      case MIN_BIN_GREATER_THAN_MAX: return "Minimum bin is greater than maximum one";
      case BIN_OUT_OF_RANGE: return "Bin out of range";
      case INVALID_NUMBER_OF_BINS: return "Invalid number of bins";
      case LIMITS_NOT_FOUND: return "Limits not found";
      case INVALID_LIMITS: return "Invalid limits";
      case SIGMA_NOT_FOUND: return "Sigma not found";
      case DATA_NOT_FOUND: return "Data not found";
      case CORRUPTED_DATA: return "Corrupted data";
      case NEGATIVE_BIN_VALUE: return "Negative bin value found";
      default: return "Unknown error";
      };
    }

	
    constexpr size_t maxDims = 30;

    typedef std::pair<double, double> limitsType;

    template<std::size_t dim = 1, class Grid = grids::RegularGrid<dim>>
    class multiDimension{

      static_assert(dim <= maxDims,
		    "penred::measurements: "
		    "Maximum number of dimensions exceeded");

    public:
      
    protected:

      // Variables
      Grid grid;

      static constexpr const unsigned nHeaders = dim + 2;
      std::array<std::string, nHeaders> headers; 

      // Initialization functions

      // + Generic initializations

      template<size_t dimInit>
      inline std::enable_if_t< (dimInit < dim), int>
      initDims(const std::array<unsigned long, dimInit>& nBinsIn,
               const std::array<std::vector<double>, dimInit>& edgesIn){

        //Init auxiliary arrays
        std::array<unsigned long, dim> nBinsAux;
        std::fill(nBinsAux.begin(), nBinsAux.end(), 1ul);

        std::array<std::vector<double>, dim> edgesAux;
        const std::vector<double> defaultEdges{-1.0e35, 1.0e35};
        for(std::vector<double>& edges : edgesAux)
          edges = defaultEdges;

        for(size_t i = 0; i < dimInit; ++i){
          nBinsAux[i] = nBinsIn[i];
        }
        for(size_t i = 0; i < dimInit; ++i){
          edgesAux[i] = edgesIn[i];
        }

        return initDims(nBinsAux, edgesAux);
      }

      template<size_t dimInit>
      inline std::enable_if_t< (dimInit > dim), int>
      initDims(const std::array<unsigned long, dimInit>& nBinsIn,
               const std::array<std::vector<double>, dimInit>& edgesIn) = delete;

      template<size_t dimInit>
      std::enable_if_t< (dimInit == dim), int>
      initDims(const std::array<unsigned long, dimInit>& nBinsIn,
               const std::array<std::vector<double>, dimInit>& edgesIn){
        return grid.init(nBinsIn, edgesIn);
      }

      
      // With limit pairs (for regular grids)
      
      inline int initDims(const std::vector<unsigned long>& nBinsIn,
			  const std::vector<std::pair<double, double>>& limitsIn){
	if(nBinsIn.size() != limitsIn.size())
	  return errors::DIMENSION_MISMATCH;

	//Init auxiliary arrays
	std::array<unsigned long, dim> nBinsAux;
	std::fill(nBinsAux.begin(), nBinsAux.end(), 1ul);

	std::array<std::pair<double, double>, dim> limitsAux;
	const std::pair<double, double> defaultLimit(-1.0e35, 1.0e35);
	std::fill(limitsAux.begin(), limitsAux.end(), defaultLimit);

	for(size_t i = 0; i < nBinsIn.size(); ++i){
	  nBinsAux[i] = nBinsIn[i];
	}
	for(size_t i = 0; i < limitsIn.size(); ++i){
	  limitsAux[i] = limitsIn[i];
	}

	return initDims(nBinsAux, limitsAux);	
      }

      template<size_t dimInit>
      int initDims(const std::array<unsigned long, dimInit>& nBinsIn,
                   const std::array<std::pair<double, double>, dimInit>& limitsIn){
        
        std::array<std::vector<double>, dimInit> limitsAux;
        for(size_t d = 0; d < dimInit; ++d){
          limitsAux[d].resize(2);
          limitsAux[d][0] = limitsIn[d].first;
          limitsAux[d][1] = limitsIn[d].second;
        }
        return initDims(nBinsIn, limitsAux);
      }

      template<size_t binDims, size_t limitsDims>
      inline int initDims(const unsigned long(&nBinsIn)[binDims],
			  const std::pair<double, double>(&limitsIn)[limitsDims]){

	static_assert(binDims == limitsDims,
		      "Bins and limits dimensions mismatch.");

	//Create arrays
	std::array<unsigned long, binDims> auxBins;
	std::array<std::pair<double, double>, limitsDims> auxLimits;

	for(size_t i = 0; i < binDims; ++i){
	  auxBins[i] = nBinsIn[i];
	}
	for(size_t i = 0; i < limitsDims; ++i){
	  auxLimits[i] = limitsIn[i];
	}
	
	return initDims(auxBins,auxLimits);
	
      }

      // Grid copy initialization

      template<size_t dimInit>
      inline int initDims(const multiDimension<dimInit, Grid>& c){
        this->grid = c.grid;
        return errors::SUCCESS;
      }
      
      inline int initDims(){
	std::array<unsigned long, 1> auxBins;
	std::array<std::vector<double>, 1> auxEdges;

	auxBins[0] = 1;
	auxEdges[0] = std::vector<double>{-1.0e35, 1.0e35};
	
	return initDims(auxBins, auxEdges);
      }
      
      //Copy functions
      inline void copyDimInfo(const multiDimension<dim, Grid>& o){
        *this = o;
      }
      
    public:

      //Variables
      std::string description;
      std::string title;

      //Constructors
      multiDimension(const multiDimension&) = default;
      multiDimension(multiDimension&&) = default;
      multiDimension& operator=(const multiDimension&) = default;
      multiDimension& operator=(multiDimension&&) = default;      
      inline multiDimension(){
        initHeaders();
        initDims();
      }

      //Check compatibility functions
      template<size_t auxDim, class auxGrid>
      typename std::enable_if_t<auxDim == dim && std::is_same<Grid, auxGrid>::value, bool>
      compatibleDims(const multiDimension<auxDim, auxGrid>& o) const noexcept { return grid.sameAs(o.grid); }

      template<size_t auxDim, class auxGrid>
      typename std::enable_if_t<auxDim != dim || !std::is_same<Grid, auxGrid>::value, bool>
      compatibleDims(const multiDimension<auxDim, auxGrid>&) const noexcept {
        return false; //Dimensions mismatch
      }
      
      //Loop functions
      void forEach(const std::function<void(const unsigned long,
		   const std::array<unsigned long, dim>&)>& f) const {

	//Iterates calling the function "f" for each bin, providing the global
	//bin index and the local index for each dimension
	
	//Create an array with local dimensions indexes
	std::array<unsigned long, dim> indexes;
	std::fill(indexes.begin(), indexes.end(), 0ul);
	
	for(unsigned long i = 0; i < totalBins(); ++i){

	  //Call user function
	  f(i, indexes);

	  //Increase first dimension index
	  ++indexes[0];
	  //Check for other dimensions index increment
	  for(size_t idim = 0; idim < dim; ++idim){
	    if(indexes[idim] >= grid.nBins[idim]){
	      
	      indexes[idim] = 0;
	      if(idim < dim-1){
		++indexes[idim+1];
	      }
	    }
	    else{
	      break;
	    }	    
	  }
	}
      }

      int forEach(const std::array<std::pair<unsigned long, unsigned long>, dim>& binLimits,
		  const std::function<void(const unsigned long,
		  const std::array<unsigned long, dim>&)>& f) const {

	//Iterates calling the function "f" for each bin in the specified limits,
	//providing the global bin index and the local index for each dimension

	//Check limits
	for(size_t idim = 0; idim < dim; ++idim){
	  if(binLimits[idim].first >= binLimits[idim].second){
	    return errors::MIN_BIN_GREATER_THAN_MAX;
	  }
	  if(binLimits[idim].second > grid.nBins[idim])
	    return errors::BIN_OUT_OF_RANGE;	  
	}

	//Calculate the number of bins to skip in each dimension when the limit is reached
	std::array<unsigned long, dim> toSkip;
	for(size_t idim = 0; idim < dim; ++idim){
	  toSkip[idim] = (grid.nBins[idim] - binLimits[idim].second) + binLimits[idim].first;
	  toSkip[idim] *= grid.binsPerIncrement[idim];
	}

	//Store bin indexes in each dimension
	std::array<unsigned long, dim> indexes;

	//Init dimension bin to lower bin limits
	size_t globIndex = 0;
	for(size_t idim = 0; idim < dim; ++idim){
	  indexes[idim] = binLimits[idim].first;
	  globIndex += indexes[idim]*grid.binsPerIncrement[idim];
	}

	//Iterate over bins in limits
	while(globIndex < totalBins()){

	  //Call user function
	  f(globIndex, indexes);
	  
	  //Increase global index
	  ++globIndex;
	  
	  //Increase first dimension index
	  ++indexes[0];
	  
	  //Check for other dimensions index increment
	  for(size_t idim = 0; idim < dim; ++idim){
	    
	    if(indexes[idim] >= binLimits[idim].second){
	      indexes[idim] = binLimits[idim].first;

	      //Increase global index
	      globIndex += toSkip[idim];
	      
	      if(idim < dim-1){
		++indexes[idim+1];
	      }
	    }
	    else{
	      break;
	    }
	    
	  }
	}

	return errors::SUCCESS;
      }

      inline int forEach(const std::vector<std::array<unsigned long, 3>>& binLimits,
			 const std::function<void(const unsigned long,
			 const std::array<unsigned long, dim>&)>& f) const {

	std::array<std::pair<unsigned long, unsigned long>, dim> auxBinLimits;
	for(size_t i = 0; i < dim; ++i)
	  auxBinLimits[i] = std::pair<unsigned long, unsigned long>(0lu, grid.nBins[i]);

	for(size_t i = 0; i < binLimits.size(); ++i){
	  unsigned long idim = binLimits[i][0];
	  if(idim >= dim){
	    return errors::DIMENSION_OUT_OF_RANGE;
	  }
	  auxBinLimits[idim] =
	    std::pair<unsigned long, unsigned long>(binLimits[i][1], binLimits[i][2]);
	}

	return forEach(auxBinLimits, f);
      }

      //Init functions
      inline void initHeaders(){
	for(size_t i = 0; i < dim; ++i){
	  headers[i] = std::string("Dimension ") + std::to_string(i);
	}
	
	headers[dim] = "Value";
	headers[dim+1] = "Uncertainty";	
      }

      //Headers functions
      inline const std::string& readDimHeader(const unsigned idim) const {
	static const std::string emptyString("");
	if(idim >= dim){
	  return emptyString;
	}
	return headers[idim];
      }
      inline const std::string& readValueHeader() const {
	return headers[dim];
      }
      inline const std::string& readSigmaHeader() const {
	return headers[dim+1];
      }

      inline int setDimHeader(const unsigned idim, const std::string& h){

	if(idim > dim){
	  return errors::DIMENSION_OUT_OF_RANGE;
	}
	
	headers[idim] = h;

	//Replace all '|'
	std::string::size_type pos = headers[idim].find('|');
	while(pos != std::string::npos){
	  headers[idim][pos] = '!';
	  pos = headers[idim].find('|', pos);
	}
	headers[idim] = trim(headers[idim]);

	return errors::SUCCESS;	
      }
      inline void setValueHeader(const std::string& h){
	headers[dim] = h;

	//Replace all '|'
	std::string::size_type pos = headers[dim].find('|');
	while(pos != std::string::npos){
	  headers[dim][pos] = '!';
	  pos = headers[dim].find('|', pos);
	}
	headers[dim] = trim(headers[dim]);
      }
      inline void setSigmaHeader(const std::string& h){
	headers[dim+1] = h;

	//Replace all '|'
	std::string::size_type pos = headers[dim+1].find('|');
	while(pos != std::string::npos){
	  headers[dim+1][pos] = '!';
	  pos = headers[dim+1].find('|', pos);
	}
	headers[dim+1] = trim(headers[dim+1]);
      }

      //Get functions
      inline unsigned long totalBins() const {return grid.totalBins;}      
      const std::array<unsigned long, dim>& readDimBins() const { return grid.nBins; }
      const std::array<std::pair<double, double>, dim>& readLimits() const {
        return grid.readLimits();
      }
      inline double readBinWidth(const size_t idim, const unsigned ibin = 0) const {
        return grid.binWidth(idim,ibin);
      }
      inline unsigned long getNBins(const unsigned idim) const { return grid.nBins[idim]; }
      inline unsigned long getNBins() const { return totalBins(); }
      inline unsigned long effectiveDim() const { return grid.effectiveDim(); }
      const Grid& readGrid() const { return grid; }

      //Index functions
      /**
       * @brief Converts D-dimensional bin coordinates to a 1D flat vector offset.
       * 
       * @param index Array of bin indices [i_0, i_1, ..., i_{D-1}].
       * @return 1D index offset into flat data arrays.
       */
      inline unsigned long getGlobalIndex(const std::array<unsigned long, dim>& dimIndexes)const{
        // Calculate the global index from local indexes in each dimension
        return grid.globalIndex(dimIndexes);
      }
      
      //Stringify functions
      std::string stringifyInfo() const {

	std::stringstream buf;
	
	for(size_t i = 0; i < dim; ++i){
	  buf << "\n" << headers[i] << ":\n"
	      << "  + Number of bins:\n     "
	      << grid.nBins[i] << "\n"
	      << "  + Limits:\n     [";
	  if(grid.readLimits()[i].first < -1.0e20)
	    buf << "-Inf, ";
	  else
	    buf << grid.readLimits()[i].first << ", ";

	  if(grid.readLimits()[i].second > 1.0e20)
	    buf << " Inf";
	  else
	    buf << grid.readLimits()[i].second;
	    
	  buf << ")" << std::endl;
	}
	return buf.str();
      }

      //Print functions
      void printDims(FILE* fout,
                     const bool printOnlyEffective = false) const{

        //Print description
        if(!description.empty()){
          fprintf(fout, "#\n");

          //Get next endLine in description string
          std::string::size_type endLinePos = description.find('\n');
          fprintf(fout, "# %s\n", description.substr(0,endLinePos).c_str());
          while(endLinePos != std::string::npos){
            std::string::size_type initPos = endLinePos+1;
            endLinePos = description.find('\n',initPos);
            fprintf(fout, "# %s\n", description.substr(initPos,endLinePos-initPos).c_str());
          }
        }

        std::array<std::string, dim> dimHeaders;
        for(size_t d = 0; d < dim; ++d)
          dimHeaders[d] = headers[d];

        grid.printDims(fout, printOnlyEffective, dimHeaders);
    
      }

      void printData(FILE* fout,
		     const std::function<
		     std::pair<double,double>(const unsigned long,
		     const std::array<unsigned long, dim>&)
		     > fvalue,
		     const unsigned nSigma,
		     const bool printCoordinates,
		     const bool printBinNumber,
		     const bool printOnlyEffective = false) const {

	//Print description and dimension information
	printDims(fout, printOnlyEffective);
	
	//Print sigma multiplier
	fprintf(fout, "# Printed sigmas:\n");
	fprintf(fout, "# %u\n", nSigma);

	//Calculate spaces required to print each dimension information
	constexpr unsigned long reqSpaceBins = 5;
	constexpr unsigned long reqSpaceCoor = 16;
	const unsigned long reqSpaceNums =
	  (printBinNumber ? reqSpaceBins : 0) + (printCoordinates ? reqSpaceCoor : 0);
	std::array<int, nHeaders> headersSpace;
	if(printBinNumber || printCoordinates){
	  for(size_t iHeader = 0; iHeader < dim; ++iHeader){
	    if(reqSpaceNums < headers[iHeader].length()){
	      headersSpace[iHeader] = headers[iHeader].length();
	    }else{
	      headersSpace[iHeader] = reqSpaceNums;
	    }
	  }
	}

	//Set header space for value and sigma
	headersSpace[dim]   = std::max(15u, static_cast<unsigned>(headers[dim].length()));
	headersSpace[dim+1] = std::max(13u, static_cast<unsigned>(headers[dim+1].length()));

	//Print dimensions headers
	fprintf(fout, "#");
	if(printBinNumber || printCoordinates){
	  for(unsigned long idim = 0; idim < dim; ++idim){
	    if(grid.nBins[idim] > 1){
	      fprintf(fout, " %*s |",
		      headersSpace[idim], headers[idim].c_str());
	    }
	  }
	}
	//Print value and sigma headers
	for(unsigned long iHeader = dim; iHeader < nHeaders; ++iHeader){
	  fprintf(fout, " %*s |",
		  headersSpace[iHeader], headers[iHeader].c_str());	  
	}	  
	
	fprintf(fout, "\n");

	//Create an array to store local dim indexes
	std::array<unsigned long, dim> indexes;
	std::fill(indexes.begin(), indexes.end(), 0lu);

	for(unsigned long i = 0; i < totalBins(); ++i){

	  fprintf(fout, " ");
	  //Print dimensions bin and coordinates information
	  for(size_t idim = 0; idim < dim; ++idim){
	    
	    if(grid.nBins[idim] == 1){
	      //Skip dimensions with a single bin
	      continue;
	    }
  
	    //Print bin information
	    if(printBinNumber){
	      if(printCoordinates){
		fprintf(fout, " %4lu", indexes[idim]);
	      }
	      else{
		fprintf(fout, " %*lu  ", headersSpace[idim], indexes[idim]);
	      }
	    }

	    //Print position information
	    if(printCoordinates){
	      if(printBinNumber){
            fprintf(fout, " %*.5E  ",headersSpace[idim]-5, grid.binLower(idim, indexes[idim]));
	      }
	      else{
            fprintf(fout, " %*.5E  ",headersSpace[idim], grid.binLower(idim, indexes[idim]));
	      }
	    }
	  }

	  //Print value information and error
	  std::pair<double, double> val = fvalue(i, indexes);
	
	  fprintf(fout, " %*.5E   %*.2E\n",
		  headersSpace[dim], val.first,
		  headersSpace[dim+1], static_cast<double>(nSigma)*val.second);

	  //Increase first dimension index
	  ++indexes[0];
	  //Check for other dimensions index increment
	  for(size_t idim = 0; idim < dim; ++idim){
	    if(indexes[idim] >= grid.nBins[idim]){
	      
	      if(grid.nBins[idim] > 1){
		//Print a blank line to separate coordinate blocks
		fprintf(fout, "\n");
	      }
	      indexes[idim] = 0;
	      if(idim < dim-1){
		++indexes[idim+1];
	      }
	    }
	    else{
	      break;
	    }
	    
	  }
	}	
      }

      int print2DMatrixData(const char* prefix,
			    const std::function<
			    std::pair<double,double>(const unsigned long,
						     const std::array<unsigned long, dim>&)
			    > fvalue,
			    const bool printOnlyEffective = false){

	//Create an array to store local dim indexes
	std::array<unsigned long, dim> indexes;
	std::fill(indexes.begin(), indexes.end(), 0lu);

	//Check the number of dimensions
	if(dim < 2){
	  //Only one dimension, print all values in a single row
	  std::string baseFilename(prefix);
	  FILE* fval = fopen((baseFilename + ".dat").c_str(), "w");
	  if(fval == nullptr){
	    return 1;
	  }
	  FILE* ferr = fopen((baseFilename + "_err.dat").c_str(), "w");
	  if(ferr == nullptr){
        fclose(fval);
	    return 1;
	  }
	  
	  for(unsigned long i = 0; i < totalBins(); ++i){
	    //Get the value and error
	    std::pair<double, double> val = fvalue(i, indexes);

	    //Print them
	    fprintf(fval,"%.5E ", val.first);
	    fprintf(ferr,"%.5E ", val.second);
	  }

	  //Close files
	  fclose(fval);
	  fclose(ferr);
	}else{
	  //Two or more dimensions found, create
	  //bidimensional matrix for each "plane"
	  
	  //Iterate all bins
	  unsigned long k = 0;
	  while(k < totalBins()){

	    //Create the files to store the next data plane
	    std::string baseFilename = prefix;
	    if(printOnlyEffective){
	      for(size_t idim = 2; idim < dim; ++idim){
		if(grid.nBins[idim] > 1) //Add only efective dimensions to filename
		  baseFilename += "_" + std::to_string(indexes[idim]);
	      }
	    }
	    else{
	      for(size_t idim = 2; idim < dim; ++idim){
		baseFilename += "_" + std::to_string(indexes[idim]);
	      }
	    }
	    FILE* fval = fopen((baseFilename + ".dat").c_str(), "w");
	    if(fval == nullptr){
	      return 1;
	    }
	    FILE* ferr = fopen((baseFilename + "_err.dat").c_str(), "w");
	    if(ferr == nullptr){
	      return 1;
	    }

	    //Iterate the first two dimensions
	    for(size_t j = 0; j < grid.nBins[1]; ++j){
	      for(size_t i = 0; i < grid.nBins[0]; ++i){
		//Get the value and error
		std::pair<double, double> val = fvalue(k, indexes);
	    
		//Print them
		fprintf(fval,"%.5E ", val.first);
		fprintf(ferr,"%.5E ", val.second);

		//Increase counters
		++indexes[0];
		++k;
	      }
	      //Row finish, begin a new line
	      fprintf(fval,"\n");
	      fprintf(ferr,"\n");
	      
	      //Fix counters
	      indexes[0] = 0;
	      ++indexes[1];
	    }

	    //Check for other dimensions index increment
	    for(size_t idim = 1; idim < dim; ++idim){
	      if(indexes[idim] >= grid.nBins[idim]){
	      
		indexes[idim] = 0;
		if(idim < dim-1){
		  ++indexes[idim+1];
		}
	      }
	      else{
		break;
	      }	    
	    }

	    //Close files
	    fclose(fval);
	    fclose(ferr);
	  }
	}

	return 0;
      }
      
      //Read function
      int loadData(std::vector<double>& data,
		   std::vector<double>& sigma,
		   std::istream& in) {

	//Clear data
	initDims();
	
	std::string line;
    
	//Skip lines until "# Dimensions" is found
	bool found = false;
	bool textInDescription = false;
	while(std::getline(in, line)){
	  if(line.find("# Dimensions:") == 0){
	    found = true;
	    break;
	  }
	  line = trim(line);
	  if(line.size() > 0){
	    if(line[0] == '#'){
	      line.erase(0,1);
	      line = trim(line);
	    }
	  }

	  if(line.empty() && !textInDescription){
	    continue;
	  }

	  if(line.empty()){
	    description += '\n';
	  }
	  else{
	    if(textInDescription){
	      description += '\n' + line;
	    }
	    else{
	      description += line;
	      textInDescription = true;
	    }
	  }
	}

	if(!found){
	  return errors::DIMENSION_NOT_FOUND;
	}

    std::array<std::string, dim> dimHeaders;
    unsigned long readEffectiveDim;
    int err = grid.loadDims(in, dimHeaders, readEffectiveDim);
    if(err != errors::SUCCESS)
      return err;
    for(size_t d = 0; d < dim; ++d)
      headers[d] = dimHeaders[d];

	// ** Sigma
	found = false;
	while(std::getline(in, line)){
	  if(line.find("# Printed sigmas:") == 0){
	    found = true;
	    break;
	  }
	}

	if(!found){
	  return errors::SIGMA_NOT_FOUND;
	}

	//Read printed sigmas
	std::getline(in, line);
	int nSigmasAux;
	if(sscanf(line.c_str(), " %*c %d ", &nSigmasAux) != 1){
	  return errors::SIGMA_NOT_FOUND;
	}	

	double nSigmas = static_cast<double>(std::abs(nSigmasAux));

	// ** Headers

	//Read header line
	std::getline(in, line);

	//Parse value and sigma headers
	std::string::size_type lastBar = line.find_last_of('|');
	if(lastBar != std::string::npos){
	  std::string::size_type lastBar2 = line.find_last_of('|', lastBar-1);
	  if(lastBar2 != std::string::npos){
	    std::string::size_type lastBar3 = line.find_last_of('|', lastBar2-1);
	    if(lastBar3 != std::string::npos){
	      headers[dim] = line.substr(lastBar3+1, lastBar2-lastBar3-1);
	      headers[dim+1] = line.substr(lastBar2+1, lastBar-lastBar2-1);

	      //Trim header left spaces
	      headers[dim] = trim(headers[dim]);
	      headers[dim+1] = trim(headers[dim+1]);
	    }
	  }
	}
	
	// ** Data
	data.resize(totalBins());
	sigma.resize(totalBins());

	//Read the first non comment line (First data bin)
	found = false;
	while(std::getline(in, line)){
	  if(!line.empty()){
	    char firstChar;
	    if(sscanf(line.c_str(), " %c ", &firstChar) == 1){
	      if(firstChar != '#'){
		//First non empty/comment line found
		found = true;
		break;
	      }
	    }
	  }
	}

	if(!found){
	  return errors::DATA_NOT_FOUND;
	}

	//Count the number of numbers in the line
	std::stringstream ssline;
	ssline.str(line);

	size_t nNums = 0;
	while(true){
	  double aux;
	  ssline >> aux;
	  if(!ssline){
	    break;
	  }
	  ++nNums;
	}

	if(nNums < 2){
	  return errors::CORRUPTED_DATA;
	}
	
	size_t toSkip = nNums-2;	
	if(toSkip != 0 &&
	   toSkip != 2*readEffectiveDim &&
	   toSkip != readEffectiveDim){
	  return errors::CORRUPTED_DATA;
	}

	//Save first bin results
	ssline.str("");
	ssline.clear();
	ssline.str(line);
	//Skip coordinate and bin numbers
	for(size_t iskip = 0; iskip < toSkip; ++iskip){
	  double dummy;
	  ssline >> dummy;
	}

	//Read value and sigma
	ssline >> data[0];
	ssline >> sigma[0];
	sigma[0] /= nSigmas;

    
	for(unsigned long i = 1; i < totalBins(); ++i){

	  //Skip coordinate and bin numbers
	  for(size_t iskip = 0; iskip < toSkip; ++iskip){
	    double dummy;
	    in >> dummy;
	  }

	  //Read value information and error
	  in >> data[i];
	  if(!in){
	    return errors::CORRUPTED_DATA;
	  }
	  in >> sigma[i];
	  if(!in){
	    return errors::CORRUPTED_DATA;
	  }
	  sigma[i] /= nSigmas;
	}

	return errors::SUCCESS;
      }
      
    };
    
    template<class type, size_t dim = 1, class Grid = grids::RegularGrid<dim>>
    class results : public multiDimension<dim, Grid>{

      void resetData(){
        //Resize vectors
        data.resize(this->totalBins());
        std::fill(data.begin(), data.end(), static_cast<type>(0));

        sigma.resize(this->totalBins());
        std::fill(sigma.begin(), sigma.end(), 0.0);
      }
      
    public:

      template<class T, size_t D, class G> friend class results;
      
      std::vector<type> data;
      std::vector<double> sigma;

      //Constructors
      results(const results&) = default;
      results(results&&) = default;
      results& operator=(const results&) = default;
      results& operator=(results&&) = default;
      inline results(){
        clear();
      }

      //Destructor
      ~results() = default;

      //Get functions
      const std::vector<type>& readData() const { return data; }
      const std::vector<double>& readSigma() const { return sigma; }

      //Init functions
      template<size_t dimInit>
      inline int init(const std::array<unsigned long, dimInit>& nBinsIn,
                      const std::array<std::vector<double>, dimInit>& edgesIn){
	
        //Init dimensions
        int err = this->initDims(nBinsIn, edgesIn);
    	if(err != errors::SUCCESS)
          return err;

        resetData();
        return errors::SUCCESS;    
      }
            
      inline int init(const std::vector<unsigned long>& nBinsIn,
		      const std::vector<std::pair<double, double>>& limitsIn){

	//Init dimensions
	int err = this->initDims(nBinsIn, limitsIn);
	if(err != errors::SUCCESS)
	  return err;
    
    resetData();
	return errors::SUCCESS;
      }

      inline int init(const std::vector<unsigned long>& nBinsIn,
		      const std::vector<std::pair<double, double>>& limitsIn,
		      const std::vector<type>& dataIn,
		      const std::vector<double>& sigmaIn){

	//Init dimensions
	int err = this->initDims(nBinsIn, limitsIn);
	if(err != errors::SUCCESS)
	  return err;

	//Check dimensions
	if(dataIn.size() != this->totalBins() || sigmaIn.size() != this->totalBins()){
	  return errors::DIMENSION_MISMATCH; 
	}
	
	data = dataIn;
	sigma = sigmaIn;

	return errors::SUCCESS;
      }      

      template<size_t dimInit>
      int init(const std::array<unsigned long, dimInit>& nBinsIn,
	       const std::array<std::pair<double, double>, dimInit>& limitsIn){
	
	//Init dimensions
	int err = this->initDims(nBinsIn, limitsIn);
	if(err != errors::SUCCESS)
	  return err;
    
	//Resize vectors
	data.resize(this->totalBins());
	std::fill(data.begin(), data.end(), static_cast<type>(0));

	sigma.resize(this->totalBins());
	std::fill(sigma.begin(), sigma.end(), 0.0);

	return errors::SUCCESS;    
      }

      template<size_t dimInit>
      inline int init(const results<type, dimInit, Grid>& c){
        return init(c.grid.nBins, c.grid.getInitEdges());
      }

      template<size_t binDims, size_t limitsDims>
      inline int initFromLists(const unsigned long(&nBinsIn)[binDims],
			       const std::pair<double, double>(&limitsIn)[limitsDims]){

	static_assert(binDims == limitsDims,
		      "Bins and limits dimensions mismatch.");

	//Create arrays
	std::array<unsigned long, binDims> auxBins;
	std::array<std::pair<double, double>, limitsDims> auxLimits;

	for(size_t i = 0; i < binDims; ++i){
	  auxBins[i] = nBinsIn[i];
	}
	for(size_t i = 0; i < limitsDims; ++i){
	  auxLimits[i] = limitsIn[i];
	}
	
	return init(auxBins,auxLimits);
	
      }

      inline int init(){
	std::array<unsigned long, 1> auxBins;
	std::array<std::pair<double, double>, 1> auxLimits;

	auxBins[0] = 1;
	auxLimits[0] = std::pair<double,double>(-1.0e35, 1.0e35);
	
	return init(auxBins, auxLimits);
      }
      
      //Clear function
      inline void clear(){
	init();	
	this->initHeaders();
      }

      /**
       * Extract a single linearly interpolated value at an arbitrary point
       * within the grid. Returns both the value and its uncertainty.
       * 
       * @param position Array of coordinates in each dimension
       * @param value Output interpolated value
       * @param uncertainty Output interpolated uncertainty
       * @return Error code (SUCCESS or error)
       */
      int extractValue(const std::array<double, dim>& position,
                       type& value,
                       double& uncertainty) const {
        if(dim == 0){
          return errors::DIMENSION_OUT_OF_RANGE;
        }
    
        // Find bracketing indices and fractions for each dimension
        std::array<unsigned long, dim> lowerIdx;
        std::array<unsigned long, dim> upperIdx;
        std::array<double, dim> fractions;
        this->grid.bracket(position, lowerIdx, upperIdx, fractions);
    
        // Perform multi-linear interpolation
        // Number of corners in the hypercube: 2^dim
        const unsigned long nCorners = 1ul << dim;
    
        double dvalue = 0.0;
        double sigma2 = 0.0;
    
        for(unsigned long corner = 0; corner < nCorners; ++corner) {
          // Build index for this corner and calculate weight
          std::array<unsigned long, dim> idx;
          double weight = 1.0;
        
          for(size_t d = 0; d < dim; ++d) {
            bool useUpper = (corner >> d) & 1;
            idx[d] = useUpper ? upperIdx[d] : lowerIdx[d];
            weight *= useUpper ? fractions[d] : (1.0 - fractions[d]);
          }
        
          unsigned long globIdx = this->getGlobalIndex(idx);
          dvalue += weight * static_cast<double>(data[globIdx]);
          sigma2 += weight * weight * sigma[globIdx] * sigma[globIdx];
        }

        value = static_cast<type>(dvalue);
        uncertainty = std::sqrt(sigma2);
    
        return errors::SUCCESS;
      }

      inline int extractValue(const std::vector<double>& position,
                              type& value,
                              double& uncertainty) const{
        if(position.size() != dim){
          return errors::DIMENSION_MISMATCH;
        }
        std::array<double, dim> positionA;
        std::copy(position.cbegin(), position.cend(), positionA.begin());
        return extractValue(positionA, value, uncertainty);
      }

      //Auxiliary overloads for 3D, 2D and 1D
      template<size_t auxDim = dim>
      typename std::enable_if_t<auxDim == 3 && dim == 3, int>
      extractValue(const double x, const double y, const double z,
                   type& value,
                   double& uncertainty) const {
        const std::array<double, 3> position = {x,y,z};
        return extractValue(position,value,uncertainty);
      }

      template<size_t auxDim = dim>
      typename std::enable_if_t<auxDim == 2 && dim == 2, int>
      extractValue(const double x, const double y,
                   type& value,
                   double& uncertainty) const {
        const std::array<double, 2> position = {x,y};
        return extractValue(position,value,uncertainty);
      }

      template<size_t auxDim = dim>
      typename std::enable_if_t<auxDim == 1 && dim == 1, int>
      extractValue(const double x,
                   type& value,
                   double& uncertainty) const {
        const std::array<double, 1> position = {x};
        return extractValue(position,value,uncertainty);
      }



      /**
       * @brief Extract an N-dimensional spectrum (slice) from this histogram.
       *
       * Produces a lower-dimensional histogram whose axes correspond to a chosen
       * subset of the source dimensions. The remaining ("fixed") dimensions are
       * sampled at user-supplied coordinates by multilinear interpolation between
       * adjacent bins.
       *
       * ### Axis mapping
       * Output axis `i` corresponds to source dimension `extractDims[i]`.
       * `extractDims` may be given in **any order** (it need not be ascending) and
       * must contain distinct, in-range dimension indices. Passing a permuted
       * `extractDims` therefore transposes the output axes — see `permute()` for
       * the pure-permutation case (`nExtract == dim`).
       *
       * ### Position convention
       * `position[k]` is the coordinate for the k-th **non-extracted** source
       * dimension, walking source dimensions `d = 0 .. dim-1` in ascending order
       * and skipping the extracted ones. This ordering is independent of the order
       * of `extractDims`, so a permuted `extractDims` does not change the meaning
       * of `position`.
       *
       * ### Interpolation
       * Bin values are treated as located at the **lower edge** of their bin
       * (matching `RegularGrid::bracket`). Along each fixed dimension, the query
       * coordinate selects a lower bin `lo` and upper bin `hi` with fraction
       * `t ∈ [0,1]`, and the result is the weighted sum over all `2^(dim-nExtract)`
       * corners of the fixed-coordinate hypercube:
       *
       *     value  = Σ_corners  w_corner * data[corner]
       *     sigma² = Σ_corners  w_corner² * sigma[corner]²
       *
       * where each `w_corner` is the product over fixed dimensions of `t` (upper
       * edge) or `1-t` (lower edge). Queries outside the grid limits are clamped
       * to the nearest edge bin (`t = 0`), i.e. no extrapolation is performed.
       *
       * Because the weights factorize, a field that is linear in the fixed
       * coordinates is reproduced **exactly** by the interpolation. For the pure
       * permutation case (`nExtract == dim`), there are no fixed dimensions, the
       * single corner has weight 1, and the result is a bit-exact copy of the
       * source bins in permuted order.
       *
       * ### Metadata
       * The output grid's binning is taken from the source grid's edges for the
       * selected dimensions. Dimension headers, value header, sigma header, title
       * and description are copied from `*this`; output dimension header `i` is
       * the source header for `extractDims[i]`.
       *
       * ### Complexity
       * `O(outBins * 2^(dim - nExtract))` where `outBins` is the total number
       * of output bins. Note the exponential factor in the number of fixed
       * dimensions: extracting a 1D spectrum from a high-dimensional histogram is
       * expensive, whereas extracting most of the dimensions is cheap.
       *
       * @tparam nExtract Number of dimensions to keep. Must satisfy
       *                   `1 <= nExtract <= dim`.
       *
       * @param extractDims Source dimensions to keep, in the desired output-axis
       *                     order. Must be distinct and `< dim`.
       * @param position     Fixed coordinates for the non-extracted dimensions,
       *                     in ascending source-dimension order (size
       *                     `dim - nExtract`).
       * @param spectrum     Output histogram. Its grid, data, sigma and headers
       *                     are overwritten on success; left in an unspecified
       *                     state on error (see notes).
       *
       * @return `errors::SUCCESS` on success;
       *         `errors::DIMENSION_REPEATED` if `extractDims` contains duplicates;
       *         `errors::DIMENSION_OUT_OF_RANGE` if any `extractDims[i] >= dim`;
       *         or any error propagated from `spectrum.init(...)`.
       *
       * @note `spectrum` must not alias `*this`. In-place extraction is not
       *       supported because `spectrum.init(...)` would zero the source data
       *       before it is read.
       *
       * @note If `spectrum.init(...)` fails, `spectrum` may be left in a partially
       *       initialized state; callers should treat it as invalid on error.
       *
       * @see extractSpectrum1D, extractSpectrum2D, permute
       */
      
      template<size_t nExtract>
      typename std::enable_if_t<(nExtract == 0 || nExtract > dim), int>      
      extractSpectrumND(const std::array<unsigned, nExtract>& extractDims,
                        const std::array<double, dim - nExtract>& position,
                        results<type, nExtract, grids::rebind_t<nExtract, Grid>>& spectrum) const{
        // Handle bad dimensions
        return errors::DIMENSION_OUT_OF_RANGE;
      }
      
      template<size_t nExtract>
      typename std::enable_if_t<(nExtract > 0 && nExtract <= dim), int>      
      extractSpectrumND(const std::array<unsigned, nExtract>& extractDims,
                        const std::array<double, dim - nExtract>& position,
                        results<type, nExtract, grids::rebind_t<nExtract, Grid>>& spectrum) const {

        // Validate dimensions to extract
        for(size_t i = 0; i < nExtract; ++i) {
          if(extractDims[i] >= dim)
            return errors::DIMENSION_OUT_OF_RANGE;
          for(size_t j = i + 1; j < nExtract; ++j) {
            if(extractDims[i] == extractDims[j])
              return errors::DIMENSION_REPEATED;
          }
        }

        // Build a per-source-dimension mask and a dummy position vector
        std::array<bool, dim> isExtracted;
        isExtracted.fill(false);
        
        for(size_t i = 0; i < nExtract; ++i)
          isExtracted[extractDims[i]] = true;

        // Extracted dims get a dummy 0.0 (never read after bracketing)
        // non-extracted dims consume "position" in ascending source-dim order.
        std::array<double, dim> auxPos;
        size_t posIdx = 0;
        for(size_t d = 0; d < dim; ++d) {
          if(isExtracted[d])
            auxPos[d] = 0.0;
          else
            auxPos[d] = position[posIdx++];
        }

        // Bracket the fixed dimensions
        std::array<unsigned long, dim> lowerIdx{}, upperIdx{};
        std::array<double, dim> fractions{};
        if(dim > nExtract)
          this->grid.bracket(auxPos, lowerIdx, upperIdx, fractions);

        // Build the output grid from the source grid (only extracted dims)
        std::array<unsigned long, nExtract> spectrumBins;
        std::array<std::vector<double>, nExtract> spectrumEdges;
        const std::array<std::vector<double>, dim> sourceEdges = this->grid.getInitEdges();
        for(size_t i = 0; i < nExtract; ++i) {
          spectrumBins[i]  = this->grid.nBins[extractDims[i]];
          spectrumEdges[i] = sourceEdges[extractDims[i]];
        }
        int err = spectrum.init(spectrumBins, spectrumEdges);
        if(err != errors::SUCCESS) return err;

        // Copy metadata
        for(size_t i = 0; i < nExtract; ++i)
          spectrum.setDimHeader(i, this->headers[extractDims[i]]);
        spectrum.setValueHeader(this->headers[dim]);
        spectrum.setSigmaHeader(this->headers[dim+1]);
        spectrum.title       = this->title;
        spectrum.description = this->description;

        // Precompute the fixed-dimension map
        constexpr size_t nFixed = dim - nExtract;
        const unsigned long nCorners = 1ul << nFixed;

        std::array<size_t, nFixed> fixedDims{};
        size_t kfixed = 0;
        for(size_t d = 0; d < dim; ++d)
          if(!isExtracted[d]) fixedDims[kfixed++] = d;

        // Iterate over every output bin and interpolate
        const unsigned long outBins = spectrum.totalBins();
        for(unsigned long ibin = 0; ibin < outBins; ibin++) {

          // Decode ibin into per-extracted-dim indices. Dim 0 is fastest-varying
          std::array<unsigned long, nExtract> outIdx;
          unsigned long remainder = ibin;
          for(size_t i = 0; i < nExtract; ++i) {
            outIdx[i] = remainder % spectrumBins[i];
            remainder /= spectrumBins[i];
          }

          double value  = 0.0;
          double sigma2 = 0.0;

          for(unsigned long corner = 0; corner < nCorners; ++corner) {
            std::array<unsigned long, dim> idx;
            double weight = 1.0;

            // Extracted dims are fixed within outIdx[i]
            for(size_t i = 0; i < nExtract; ++i)
              idx[extractDims[i]] = outIdx[i];

            // Fixed dims takes lower/upper per corner bit
            for(size_t k = 0; k < nFixed; ++k) {
              const size_t d = fixedDims[k];
              const bool useUpper = (corner >> k) & 1;
              idx[d] = useUpper ? upperIdx[d] : lowerIdx[d];
              weight *= useUpper ? fractions[d] : (1.0 - fractions[d]);
            }

            const unsigned long globIdx = this->getGlobalIndex(idx);
            value  += weight * static_cast<double>(data[globIdx]);
            sigma2 += weight * weight * sigma[globIdx] * sigma[globIdx];
          }

          spectrum.data[ibin]  = static_cast<type>(value);
          spectrum.sigma[ibin] = std::sqrt(sigma2);
        }

        return errors::SUCCESS;
      }

      /**
       * @brief Return a copy of this histogram with its axes permuted.
       *
       * Equivalent to `extractSpectrumND<dim>(perm, {}, out)` with
       * `nExtract == dim`: since there are no fixed dimensions, the corner loop
       * reduces to a single weight-1 term and the result is a **bit-exact**
       * permutation of the source bins (no interpolation is performed).
       *
       * ### Axis mapping
       * `perm[i]` is the source dimension that becomes output axis `i`. `perm`
       * must be a permutation of `{0, 1, ..., dim-1}`; any other array is
       * rejected (see return codes). The inverse mapping is: output axis `i` holds
       * source dimension `perm[i]`, so reading output index tuple `(o_0, ..., o_{d-1})`
       * returns source bin `(s_0, ..., s_{d-1})` where `s_{perm[i]} = o_i`.
       *
       * ### Metadata
       * Output dimension header `i` is the source header for `perm[i]`. Value
       * header, sigma header, title and description are copied from `*this`.
       *
       * ### Cost
       * `O(totalBins)` — a single pass, no interpolation, no corner loop
       * overhead beyond the permutation itself.
       *
       * @param perm Source dimension for each output axis. Must be a permutation
       *             of `{0, ..., dim-1}`.
       * @param out  Output histogram. Overwritten on success; `out` must not
       *             alias `*this`.
       *
       * @return `errors::SUCCESS` on success;
       *         `errors::DIMENSION_REPEATED` if `perm` contains duplicates;
       *         `errors::DIMENSION_OUT_OF_RANGE` if any `perm[i] >= dim`;
       *         or any error propagated from `out.init(...)`.
       *
       * @note This is a *permutation*, not a transpose-with-interpolation. Since
       *       `n_extract == dim`, no fixed coordinates exist and the result is a
       *       pure reindexing of `data` and `sigma`; floating-point values are
       *       preserved bit-for-bit.
       *
       * @note `out` must not alias `*this`. In-place permutation is not supported
       *       because `out.init(...)` would zero the source before it is read.
       *
       * @see extractSpectrumND
       *
       */
      
      template<size_t auxDim = dim>
      typename std::enable_if_t<(auxDim >= 1 && dim >= 1), int>
      permute(const std::array<unsigned, dim>& perm,
              results<type, dim, grids::rebind_t<dim, Grid>>& out) const {
        return extractSpectrumND<dim>(perm, std::array<double, 0>{}, out);
      }

      /**
       * @brief Extract a 2D spectrum (plane) from this histogram.
       *
       * Convenience wrapper around `extractSpectrumND<2>`. Output axis 0
       * corresponds to source dimension `dim1`, output axis 1 to source dimension
       * `dim2`. The two dimensions may be given in any order; passing
       * `extractSpectrum2D(2, 0, ...)` produces a plane whose first axis is source
       * dimension 2 and whose second axis is source dimension 0 (i.e. the transpose
       * of `extractSpectrum2D(0, 2, ...)`).
       *
       * ### Position convention
       * `position[k]` is the coordinate for the k-th non-extracted source
       * dimension, walking `d = 0 .. dim-1` and skipping `dim1` and `dim2`. This
       * is independent of the order of `dim1` and `dim2`; see `extractSpectrumND`
       * for details.
       *
       * ### Interpolation
       * Same multilinear scheme as `extractSpectrumND`: values at bin lower edges,
       * `2^(dim-2)` corners per output bin, uncertainties combined in quadrature
       * with squared weights, no extrapolation outside the limits. A field linear
       * in the fixed coordinates is reproduced exactly.
       *
       * ### Metadata
       * Output dimension headers are the source headers for `dim1` and `dim2`
       * (in that order). Value/sigma headers, title and description are copied
       * from `*this`.
       *
       * @tparam auxDim SFINAE helper; must equal `dim` and `dim >= 2`.
       *
       * @param dim1     Source dimension for output axis 0.
       * @param dim2     Source dimension for output axis 1.
       * @param position Fixed coordinates for the non-extracted dimensions
       *                 (size `dim - 2`), in ascending source-dimension order.
       * @param spectrum Output 2D histogram.
       *
       * @return `errors::DIMENSION_REPEATED` if `dim1 == dim2`;
       *         `errors::DIMENSION_OUT_OF_RANGE` if `dim1 >= dim` or `dim2 >= dim`;
       *         otherwise as `extractSpectrumND<2>`.
       *
       * @note `spectrum` must not alias `*this`.
       *
       * @see extractSpectrumND, extractSpectrum1D, permute
       *
       */
      template<size_t auxDim = dim>
      typename std::enable_if_t<(auxDim >= 2 && dim >= 2), int>
      extractSpectrum2D(const unsigned dim1, const unsigned dim2,
                        const std::array<double, dim-2>& position,
                        results<type, 2, grids::rebind_t<2, Grid>>& spectrum) const {
        const std::array<unsigned, 2> extractDims = {dim1, dim2};
        return extractSpectrumND<2>(extractDims, position, spectrum);
      }
      
      /**
       * Extract a 1D spectrum along a specified dimension at a fixed position
       * in all other dimensions, using multi-linear interpolation.
       * 
       * @param spectrumDim The dimension along which to extract the spectrum
       * @param position Fixed coordinates for all other dimensions (size = dim-1)
       * @param spectrum Output 1D spectrum
       * @return Error code (SUCCESS or error)
       */
      template<size_t auxDim = dim>
      typename std::enable_if_t<auxDim == 0 && dim == 0, int>      
      extractSpectrum1D(const unsigned,
                        const std::array<double, 0>&,
                        results<type, 1, grids::rebind_t<1,Grid>>& spectrum) const {
        // Handle no dimension case specially
        return errors::DIMENSION_OUT_OF_RANGE;
      }
      
      template<size_t auxDim = dim>
      typename std::enable_if_t<auxDim == 1 && dim == 1, int>      
      extractSpectrum1D(const unsigned,
                        const std::array<double, dim-1>&,
                        results<type, 1, grids::rebind_t<1,Grid>>& spectrum) const {
        // Handle 1D case specially (just copy)
        spectrum = *this;
        return errors::SUCCESS;
      }
      
      template<size_t auxDim = dim>
      typename std::enable_if_t<(auxDim > 1 && dim > 1), int>
      extractSpectrum1D(const unsigned spectrumDim,
                        const std::array<double, dim-1>& position,
                        results<type, 1, grids::rebind_t<1,Grid>>& spectrum) const {

        const std::array<unsigned, 1> extractDims = {spectrumDim};
        return extractSpectrumND<1>(extractDims, position, spectrum);
      }

      inline int extractSpectrum1D(const unsigned spectrumDim,
                                   const std::vector<double>& position,
                                   results<type, 1, grids::rebind_t<1,Grid>>& spectrum) const{
        if(position.size() != dim-1){
          return errors::DIMENSION_MISMATCH;
        }
        std::array<double, dim-1> positionA;
        std::copy(position.cbegin(), position.cend(), positionA.begin());
        return extractSpectrum1D(spectrumDim, positionA, spectrum);
      }
      
      //Auxiliary overloads for 4D, 3D and 2D
      template<size_t auxDim = dim>
      typename std::enable_if_t<auxDim == 4 && dim == 4, int>
      extractSpectrum1D(const unsigned spectrumDim,
                        const double coord1, const double coord2, const double coord3,
                        results<type, 1, grids::rebind_t<1,Grid>>& spectrum) const{
        const std::array<double, 3> position = {coord1, coord2, coord3};
        return extractSpectrum1D(spectrumDim,position,spectrum);
      }
      
      template<size_t auxDim = dim>
      typename std::enable_if_t<auxDim == 3 && dim == 3, int>
      extractSpectrum1D(const unsigned spectrumDim,
                        const double coord1, const double coord2,
                        results<type, 1, grids::rebind_t<1,Grid>>& spectrum) const{
        const std::array<double, 2> position = {coord1, coord2};
        return extractSpectrum1D(spectrumDim,position,spectrum);
      }

      template<size_t auxDim = dim>
      typename std::enable_if_t<auxDim == 2 && dim == 2, int>
      extractSpectrum1D(const unsigned spectrumDim,
                        const double coord,
                        results<type, 1, grids::rebind_t<1,Grid>>& spectrum) const{
        const std::array<double, 1> position = {coord};
        return extractSpectrum1D(spectrumDim,position,spectrum);
      }

      //Profile functions
      template<size_t profDim>
      int profileByBins(const std::array<size_t, profDim>& profDimsIndex,
                        const std::array<std::pair<unsigned long, unsigned long>, dim>& binLimits,
                        results<type, profDim, grids::rebind_t<profDim,Grid>>& profile) const {

        //Create a profile restricting grid dimensions to those listed at 'profDimsIndex'.
        //Only bins within the specified bin limits will be considered

        //Check profile dimension
        if(profDim > dim){
          return errors::DIMENSION_OUT_OF_RANGE;
        }
        for(size_t i = 0; i < profDim; ++i){
          if(profDimsIndex[i] >= dim)
            return errors::DIMENSION_OUT_OF_RANGE;
        }
        for(size_t i = 0; i < profDim-1; ++i){
          for(size_t j = i+1; j < profDim; ++j){
            if(profDimsIndex[i] == profDimsIndex[j])
              return errors::DIMENSION_REPEATED;
          }
        }

        std::array<unsigned long, profDim> profileBins;
        std::array<std::vector<double>, profDim> profileEdges;
        int err = this->grid.getProfileInit(profDimsIndex, binLimits, profileBins, profileEdges);
        if(err != errors::SUCCESS){
          return err;
        }
	
        //Init profile
        profile.init(profileBins, profileEdges);

        //Set headers
        for(size_t i = 0; i < profDim; ++i){
          profile.setDimHeader(i,this->headers[profDimsIndex[i]]);
        }
        profile.setValueHeader(this->headers[dim]);
        profile.setSigmaHeader(this->headers[dim+1]);
        profile.title = this->title;
        profile.description = this->description;

        err = this->
          forEach(binLimits,
                  [this, &profDimsIndex, &binLimits, &profile]
                  (const unsigned long globIndex,
                   const std::array<unsigned long, dim>& indexes) -> void{

                    //Calculate profile local indexes
                    std::array<unsigned long, profDim> profIndexes;
                    for(size_t i = 0; i < profDim; ++i){
                      profIndexes[i] =
                        indexes[profDimsIndex[i]] - binLimits[profDimsIndex[i]].first;
                    }
		    
                    //Calculate profile global indexes
                    const unsigned long iprof = profile.getGlobalIndex(profIndexes);

                    //Add contribution
                    profile.data[iprof]  += data[globIndex];
                    profile.sigma[iprof] += sigma[globIndex]*sigma[globIndex];    
			    
                  });
        if(err != errors::SUCCESS)
          return err;

        //Obtain final sigma for each bin
        for(unsigned long iprof = 0; iprof < profile.getNBins(); ++iprof){
          profile.sigma[iprof] = sqrt(profile.sigma[iprof]);
        }
	
        return errors::SUCCESS;
      }

      template<size_t profDim>
      int profileByBins(const std::array<size_t, profDim>& profDimsIndex,
			const std::vector<std::array<unsigned long, 3>>& binLimits,
                        results<type, profDim, grids::rebind_t<profDim,Grid>>& profile) const {

	std::array<std::pair<unsigned long, unsigned long>, dim> auxBinLimits;
	for(size_t i = 0; i < dim; ++i)
	  auxBinLimits[i] = std::pair<unsigned long, unsigned long>(0lu, this->grid.nBins[i]);

	for(size_t i = 0; i < binLimits.size(); ++i){
	  unsigned long idim = binLimits[i][0];
	  if(idim >= dim){
	    return errors::DIMENSION_OUT_OF_RANGE;
	  }
	  auxBinLimits[idim] =
	    std::pair<unsigned long, unsigned long>(binLimits[i][1], binLimits[i][2]);
	}

	return profileByBins(profDimsIndex, auxBinLimits, profile);
      }

      inline int profile1D(const unsigned long profDim,
			   const std::array<std::pair<unsigned long, unsigned long>, dim>& binLimits,
                           results<type, 1, grids::rebind_t<1,Grid>>& profile) const{
	std::array<size_t, 1> aux;
	aux[0] = profDim;
	return profileByBins(aux, binLimits, profile);
      }

      inline int profile1D(const unsigned long profDim,
			   const std::vector<std::array<unsigned long, 3>>& binLimits,
                           results<type, 1, grids::rebind_t<1,Grid>>& profile) const{
	std::array<size_t, 1> aux;
	aux[0] = profDim;
	return profileByBins(aux, binLimits, profile);
      }

      inline int profile1D(const unsigned long profDim,
                           results<type, 1, grids::rebind_t<1,Grid>>& profile) const{
	std::array<size_t, 1> aux;
	aux[0] = profDim;

	std::array<std::pair<unsigned long, unsigned long>, dim> binLimits;
	for(size_t i = 0; i < dim; ++i){
	  binLimits[i].first = 0;
	  binLimits[i].second = this->getNBins(i);
	}
	
	return profileByBins(aux, binLimits, profile);
      }

      inline int to1D(results<type, 1, grids::rebind_t<1,Grid>>& profile) const {
        //Create a 1D results from the actual one. The effecite dimension of the
        //current results must be equal to 1

        //Check effective dimensions
        if(this->effectiveDim() != 1){
          return errors::EFFECTIVE_DIMENSIONS_MISMATCH;
        }

        //Get effective dimensions' positions
        const std::array<unsigned long, dim>& binsPerDim = this->readDimBins();
        unsigned long dim1 = dim;
        for(size_t i = 0; i < dim; ++i){
          if(binsPerDim[i] > 1){
            dim1 = i;
            break;
          }
        }

        //Construct the profile
        return this->profile1D(dim1, profile);
      }
      
      // Profile to 2D with full array bin limits
      int profile2D(const unsigned long profDim1,
                    const unsigned long profDim2,
                    const std::array<std::pair<unsigned long, unsigned long>, dim>& binLimits,
                    results<type, 2, grids::rebind_t<2,Grid>>& profile) const {
    
        // Check that the two profile dimensions are different
        if(profDim1 == profDim2) {
          return errors::DIMENSION_REPEATED;
        }
    
        // Check that dimensions are within range
        if(profDim1 >= dim || profDim2 >= dim) {
          return errors::DIMENSION_OUT_OF_RANGE;
        }
    
        // Create the 2D profile dimensions array
        std::array<size_t, 2> profDimsIndex;
        profDimsIndex[0] = profDim1;
        profDimsIndex[1] = profDim2;
    
        // Call the existing profileByBins function
        return profileByBins(profDimsIndex, binLimits, profile);
      }

      // Profile to 2D with vector-based bin limits
      inline int profile2D(const unsigned long profDim1,
                           const unsigned long profDim2,
                           const std::vector<std::array<unsigned long, 3>>& binLimits,
                           results<type, 2, grids::rebind_t<2,Grid>>& profile) const {
    
        // Check that the two profile dimensions are different
        if(profDim1 == profDim2) {
          return errors::DIMENSION_REPEATED;
        }
    
        // Check that dimensions are within range
        if(profDim1 >= dim || profDim2 >= dim) {
          return errors::DIMENSION_OUT_OF_RANGE;
        }
    
        // Create the 2D profile dimensions array
        std::array<size_t, 2> profDimsIndex;
        profDimsIndex[0] = profDim1;
        profDimsIndex[1] = profDim2;
    
        // Call the existing profileByBins function with vector limits
        return profileByBins(profDimsIndex, binLimits, profile);
      }

      // Profile to 2D with no bin limits (full range)
      int profile2D(const unsigned long profDim1,
                    const unsigned long profDim2,
                    results<type, 2, grids::rebind_t<2,Grid>>& profile) const {
    
        // Check that the two profile dimensions are different
        if(profDim1 == profDim2) {
          return errors::DIMENSION_REPEATED;
        }
    
        // Check that dimensions are within range
        if(profDim1 >= dim || profDim2 >= dim) {
          return errors::DIMENSION_OUT_OF_RANGE;
        }
    
        // Create the 2D profile dimensions array
        std::array<size_t, 2> profDimsIndex;
        profDimsIndex[0] = profDim1;
        profDimsIndex[1] = profDim2;
    
        // Create full range bin limits
        std::array<std::pair<unsigned long, unsigned long>, dim> binLimits;
        for(size_t i = 0; i < dim; ++i) {
          binLimits[i].first = 0;
          binLimits[i].second = this->getNBins(i);
        }
    
        // Call the existing profileByBins function
        return profileByBins(profDimsIndex, binLimits, profile);
      }

      inline int to2D(results<type, 2, grids::rebind_t<2,Grid>>& profile) const {
        //Create a 2D results from the actual one. The effecite dimension of the
        //current results must be equal to 2

        //Check effective dimensions
        if(this->effectiveDim() != 2){
          return errors::EFFECTIVE_DIMENSIONS_MISMATCH;
        }

        //Get effective dimensions' positions
        const std::array<unsigned long, dim>& binsPerDim = this->readDimBins();
        unsigned long dim1 = dim;
        unsigned long dim2 = dim;
        for(size_t i = 0; i < dim; ++i){
          if(binsPerDim[i] > 1){
            if(dim1 >= dim){
              dim1 = i;
            }
            else if(dim2 >= dim){
              dim2 = i;
              break;
            }
          }
        }

        //Construct the profile
        return this->profile2D(dim1, dim2, profile);
      }

      // Create 1D cubic spline interpolation from a profile
      int interpolate1D(const unsigned long profDim,
                        const std::array<std::pair<unsigned long, unsigned long>, dim>& binLimits,
                        interpolation::CubicSpline<type>& spline) const {
    
        // Create 1D profile first
        results<type, 1, grids::rebind_t<1,Grid>> profile;
        int err = profile1D(profDim, binLimits, profile);
        if(err != errors::SUCCESS) {
          return err;
        }
        
        // Initialize spline
        return spline.init(profile.grid.getEdges(false)[0], profile.data);
      }

      // Overload with vector bin limits
      inline int interpolate1D(const unsigned long profDim,
                               const std::vector<std::array<unsigned long, 3>>& binLimits,
                               interpolation::CubicSpline<type>& spline) const {
    
        // Convert vector limits to array limits
        std::array<std::pair<unsigned long, unsigned long>, dim> auxBinLimits;
        for(size_t i = 0; i < dim; ++i) {
          auxBinLimits[i] = std::pair<unsigned long, unsigned long>(0lu, this->grid.nBins[i]);
        }
    
        for(size_t i = 0; i < binLimits.size(); ++i) {
          unsigned long idim = binLimits[i][0];
          if(idim >= dim) {
            return errors::DIMENSION_OUT_OF_RANGE;
          }
          auxBinLimits[idim] = std::pair<unsigned long, unsigned long>(binLimits[i][1], binLimits[i][2]);
        }
    
        return interpolate1D(profDim, auxBinLimits, spline);
      }

      // Overload with full range
      inline int interpolate1D(const unsigned long profDim,
                               interpolation::CubicSpline<type>& spline) const {
    
        // Create full range bin limits
        std::array<std::pair<unsigned long, unsigned long>, dim> binLimits;
        for(size_t i = 0; i < dim; ++i) {
          binLimits[i].first = 0;
          binLimits[i].second = this->getNBins(i);
        }
    
        return interpolate1D(profDim, binLimits, spline);
      }

      // Create 2D bicubic spline interpolation from a profile
      int interpolate2D(const unsigned long profDim1,
                        const unsigned long profDim2,
                        const std::array<std::pair<unsigned long, unsigned long>, dim>& binLimits,
                        interpolation::BicubicSpline<type>& spline) const {
    
        // Create 2D profile first
        results<type, 2, grids::rebind_t<2,Grid>> profile;
        int err = profile2D(profDim1, profDim2, binLimits, profile);
        if(err != errors::SUCCESS) {
          return err;
        }

        //Get profile edges
        const std::array<std::vector<double>, 2> edges = profile.grid.getEdges(false);

        // Initialize bicubic spline
        return spline.init(edges[0], edges[1], profile.data);
      }

      // Overload with vector bin limits
      inline int interpolate2D(const unsigned long profDim1,
                               const unsigned long profDim2,
                               const std::vector<std::array<unsigned long, 3>>& binLimits,
                               interpolation::BicubicSpline<type>& spline) const {
    
        // Convert vector limits to array limits
        std::array<std::pair<unsigned long, unsigned long>, dim> auxBinLimits;
        for(size_t i = 0; i < dim; ++i) {
          auxBinLimits[i] = std::pair<unsigned long, unsigned long>(0lu, this->grid.nBins[i]);
        }
    
        for(size_t i = 0; i < binLimits.size(); ++i) {
          unsigned long idim = binLimits[i][0];
          if(idim >= dim) {
            return errors::DIMENSION_OUT_OF_RANGE;
          }
          auxBinLimits[idim] = std::pair<unsigned long, unsigned long>(binLimits[i][1], binLimits[i][2]);
        }
    
        return interpolate2D(profDim1, profDim2, auxBinLimits, spline);
      }

      // Overload with full range
      inline int interpolate2D(const unsigned long profDim1,
                               const unsigned long profDim2,
                               interpolation::BicubicSpline<type>& spline) const {
    
        // Create full range bin limits
        std::array<std::pair<unsigned long, unsigned long>, dim> binLimits;
        for(size_t i = 0; i < dim; ++i) {
          binLimits[i].first = 0;
          binLimits[i].second = this->getNBins(i);
        }
    
        return interpolate2D(profDim1, profDim2, binLimits, spline);
      }

      int interpolateND(const std::array<std::pair<unsigned long, unsigned long>, dim>& binLimits,
                        interpolation::TensorProductSpline<type>& spline) const {
        
        results<type, dim, grids::rebind_t<dim,Grid>> profile;
        const std::array<size_t, dim> profDimsIndex = [] {
          std::array<size_t, dim> indexes{};
          for(size_t i = 0; i < dim; ++i)
            indexes[i] = i;
          return indexes;
        }();

        int err = profileByBins(profDimsIndex, binLimits, profile);
        if(err != errors::SUCCESS)
          return err;

        const auto edges = profile.grid.getEdges(false);
        std::vector<std::vector<double>> splineAxes(dim);
        for(size_t i = 0; i < dim; ++i)
          splineAxes[i] = edges[i];
        return spline.init(splineAxes, profile.data);
      }

      inline int interpolateND(const std::vector<std::array<unsigned long, 3>>& binLimits,
                               interpolation::TensorProductSpline<type>& spline) const {
        
        results<type, dim, grids::rebind_t<dim,Grid>> profile;
        const std::array<size_t, dim> profDimsIndex = [] {
          std::array<size_t, dim> indexes{};
          for(size_t i = 0; i < dim; ++i)
            indexes[i] = i;
          return indexes;
        }();

        int err = profileByBins(profDimsIndex, binLimits, profile);
        if(err != errors::SUCCESS)
          return err;

        const auto edges = profile.grid.getEdges(false);
        std::vector<std::vector<double>> splineAxes(dim);
        for(size_t i = 0; i < dim; ++i)
          splineAxes[i] = edges[i];
        return spline.init(splineAxes, profile.data);
      }

      inline int interpolateND(interpolation::TensorProductSpline<type>& spline) const {
        
        std::array<std::pair<unsigned long, unsigned long>, dim> binLimits;
        for(size_t i = 0; i < dim; ++i) {
          binLimits[i].first = 0;
          binLimits[i].second = this->getNBins(i);
        }
        return interpolateND(binLimits, spline);
      }

      // Operations
      /**
       * Normalize so that Σ y_i = 1.
       *
       * Requires all bin values to be non-negative. If any bin has a negative
       * value, errors::NEGATIVE_BIN_VALUE is returned and the object is left
       * untouched.
       *
       * Uncertainties are propagated assuming independent bins. Because the
       * normalization sum S = Σ x_i is itself estimated from the data, the
       * normalized bins become negatively correlated:
       *
       *   σ²(y_i) = [ σ_i² − 2 y_i σ_i² + y_i² σ_S² ] / S²
       *
       * with σ_S² = Σ_j σ_j² and y_i = x_i / S.
       *
       * @return errors::SUCCESS, or an error code on failure.
       */
      inline int normalize() {

        // Compute sum and its variance
        double sum = 0.0;
        double sumVar = 0.0;
        for(unsigned long i = 0; i < this->totalBins(); ++i) {

          const double xi = static_cast<double>(data[i]);
          const double si = sigma[i];
          
          if(xi < 0.0){
            return errors::NEGATIVE_BIN_VALUE;
          }
          
          sum    += xi;
          sumVar += si*si;
        }

        //Ensure some data is recorded
        if(sum == 0.0) {
          return errors::DATA_NOT_FOUND;
        }

        const double invSum   = 1.0/sum;
        const double invSum2  = invSum*invSum;
        const double sigmaSum2 = sumVar;   // σ_S²

        for(unsigned long i = 0; i < this->totalBins(); ++i) {
          const double xi = static_cast<double>(data[i]);
          const double si = sigma[i];
          const double si2 = si*si;

          // Normalized value
          const double yi = xi * invSum;

          // Normalized uncertainty:
          // σ²(y_i) = [ σ_i² − 2 y_i σ_i² + y_i² σ_S² ] / S²
          double varY = ( si2
                          - 2.0*yi*si2
                          + yi*yi*sigmaSum2 ) * invSum2;

          if(varY < 0.0) varY = 0.0;

          data[i]  = static_cast<type>(yi);
          sigma[i] = std::sqrt(varY);
        }

        return errors::SUCCESS;
      }

      /**
       * Compute the bin-by-bin difference  dres_i = x_i - y_i, where x = *this
       * and y = o.
       *
       * The two histograms are assumed to be statistically independent, so the
       * uncertainties add in quadrature:
       *
       *     σ(dres_i)² = σ_x_i² + σ_y_i²
       *
       * Binning, headers, description, and other metadata of the output are
       * copied from *this; only `data`, `sigma`, and `title` are modified.
       *
       * @param dres  Output histogram.
       * @param o     Histogram to subtract.
       * @return errors::SUCCESS, or errors::DIMENSION_MISMATCH.
       */
      inline int subtract(results<type, dim, Grid>& dres, const results<type, dim, Grid>& o) const {

        //Check compatibility
        if(!this->compatibleDims(o)){
          return errors::DIMENSION_MISMATCH;
        }

        //Init the result object to store the differences
        dres = *this;

        //Compute differences
        for(size_t i = 0; i < this->totalBins(); ++i){
          const double si = dres.sigma[i];          
          dres.sigma[i] = std::sqrt( si*si + o.sigma[i]*o.sigma[i] );
        }
        for(size_t i = 0; i < this->totalBins(); ++i){
          dres.data[i] -= o.data[i];
        }

        //Modify the title
        dres.title += " (Differences)";

        return errors::SUCCESS;
      }

      /**
       * Subtract a constant reference value v with uncertainty s from each bin:
       *
       *     dres_i = x_i - v
       *
       * with the uncertainties adding in quadrature:
       *
       *     σ(dres_i)² = σ_x_i² + s²
       *
       * Binning, headers, description, and other metadata of the output are
       * copied from *this; only `data`, `sigma`, and `title` are modified.
       *
       * @param dres  Output histogram.
       * @param v     Constant subtracted from each bin.
       * @param s     Uncertainty on v.
       * @return errors::SUCCESS, or errors::CORRUPTED_DATA if v or s is not
       *         finite.
       */      
      inline int subtract(results<type, dim, Grid>& dres, const type v, const double s) const {

        if(!std::isfinite(static_cast<double>(v)) || !std::isfinite(s) || s < 0.0) {
          return errors::CORRUPTED_DATA;
        }
        
        //Init the result object to store the differences
        dres = *this;

        //Compute differences
        for(size_t i = 0; i < this->totalBins(); ++i){
          const double si = dres.sigma[i];          
          dres.sigma[i] = std::sqrt( si*si + s*s );
        }
        for(size_t i = 0; i < this->totalBins(); ++i){
          dres.data[i] -= v;
        }

        //Modify the title
        dres.title += " (Shifted " + std::to_string(v) + ")";

        return errors::SUCCESS;
      }

      /**
       * Compute the bin-by-bin relative comparison between this histogram (x)
       * and a reference histogram o (y):
       *
       *     dres_i = x_i / y_i - subValue
       *
       * with the first-order (delta-method) uncertainty, valid for statistically
       * independent x and y:
       *
       *     σ(dres_i)² = (σ_x_i / y_i)²  +  (x_i σ_y_i / y_i²)²
       *
       * Note that subtracting `subValue` (a constant) does not affect the
       * uncertainties: σ(x/y - subValue) = σ(x/y).
       *
       * Common uses:
       *   - subValue = 0.0 (default): plain ratio to the reference, x/y
       *   - subValue = 1.0:           standard "ratio minus one", x/v - 1
       *
       * If |y_i| < threshold, the bin is treated as having no denominator and
       * is assigned the sentinel value `div0To` with zero uncertainty. Note
       * that `subValue` is NOT applied to such bins.
       *
       * @param dres       Output histogram (binning/metadata copied from *this).
       * @param o          Reference histogram (the "y").
       * @param subValue   Constant subtracted from each ratio (default 0.0).
       *                   Use 1.0 for the standard "ratio minus one" comparison.
       * @param div0To     Sentinel assigned when the denominator bin is ~0.
       * @param threshold  Absolute threshold below which |y_i| is treated as 0.
       * @return errors::SUCCESS, or errors::DIMENSION_MISMATCH.
       */      
      inline int relative(results<type, dim, Grid>& dres,
                          const results<type, dim, Grid>& o,
                          const double subValue = 0.0,
                          const type div0To = static_cast<type>(0),
                          const double threshold = 1.0e-20) const {

        //Check compatibility
        if(!this->compatibleDims(o)){
          return errors::DIMENSION_MISMATCH;
        }

        //Init the result object to store the differences
        dres = *this;

        //Compute
        for(size_t i = 0; i < this->totalBins(); ++i){
          const double oVal = static_cast<double>(o.data[i]);
          if(std::fabs(oVal) < threshold){
            dres.sigma[i] = 0.0;
            dres.data[i] = div0To;
          } else {
            const double ioVal = 1.0/oVal;
            const double ioVal2 = ioVal*ioVal;
            const double xi = static_cast<double>(dres.data[i]);
            const double si = dres.sigma[i];
            
            dres.sigma[i] = std::sqrt( pow(ioVal*si, 2) + pow(xi*ioVal2*o.sigma[i], 2) );
            dres.data[i] = static_cast<type>(xi*ioVal - subValue);
          }
        }

        //Modify the title
        dres.title += " (Relative)";
        
        return errors::SUCCESS;
      }

      /**
       * Compute the bin-by-bin relative comparison of this histogram (x) against
       * a single reference value v with uncertainty s:
       *
       *     dres_i = x_i / v - subValue
       *
       * The uncertainty is the first-order (delta-method) propagation of the
       * ratio x_i / v, valid for statistically independent x_i and v:
       *
       *     σ(dres_i)² = (σ_x_i / v)²  +  (x_i s / v²)²
       *
       * The offset `subValue` is a constant and therefore does not contribute
       * to the uncertainty: σ(x/v - subValue) = σ(x/v).
       *
       * Common uses:
       *   - subValue = 0.0 (default): plain ratio to the reference, x/v
       *   - subValue = 1.0:           standard "ratio minus one", x/v - 1
       *
       * The binning, headers, description, and other metadata of the output are
       * copied from *this; only `data`, `sigma`, and `title` are modified. The
       * string " (Relative)" is appended to the output title.
       *
       * @param dres      Output histogram. Overwritten on success.
       * @param v         Reference value (the denominator). Must satisfy
       *                  |v| >= 1.0e-20; otherwise errors::CORRUPTED_DATA is
       *                  returned and dres is left untouched.
       * @param s         Uncertainty on v.
       * @param subValue  Constant subtracted from each ratio (default 0.0).
       *
       * @return errors::SUCCESS on success,
       *         errors::CORRUPTED_DATA if |v| is below the minimum threshold.
       *
       * @note The reference value v is treated as a single scalar, not as a
       *       per-bin histogram. For a bin-by-bin reference, use the overload
       *       that takes a results<type, dim, Grid> object.
       *
       * @note Assumes x and v are statistically independent. If v is derived
       *       from the same data as x, the covariance term is omitted and the
       *       resulting uncertainties will be incorrect.
       *
       * @note The delta-method approximation is accurate when s/|v| is small.
       *       For large relative uncertainties on v, the true distribution of
       *       the ratio is skewed and this formula underestimates the spread.
       */      
      inline int relative(results<type, dim, Grid>& dres,
                          const double v,
                          const double s,
                          const double subValue = 0.0) const {

        //Check compatibility
        if(std::fabs(v) < 1.0e-20 || s < 0.0){
          return errors::CORRUPTED_DATA;
        }

        //Init the result object to store the differences
        dres = *this;

        //Compute
        for(size_t i = 0; i < this->totalBins(); ++i){
            const double iVal = 1.0/v;
            const double iVal2 = iVal*iVal;
            const double xi = static_cast<double>(dres.data[i]);
            const double si = dres.sigma[i];

            dres.sigma[i] = std::sqrt( pow(iVal*si, 2) + pow(xi*iVal2*s, 2) );
            dres.data[i] = static_cast<type>(xi*iVal - subValue);
        }

        //Modify the title
        dres.title += " (Relative)";
        
        return errors::SUCCESS;
      }

      
      
      //Print functions
      inline void print(FILE* fout,
			const unsigned nSigma,
			const bool printCoordinates,
			const bool printBinNumber,
			const bool printOnlyEffective = false) const {

	//Print description and dimension information
	this->
	  printData(fout,
		    [this](const unsigned long i, //Function to calculate value and sigma
			   const std::array<unsigned long, dim>&) -> std::pair<double,double> {
		      return {data[i], sigma[i]};
		    },
		    nSigma,
		    printCoordinates,
		    printBinNumber,
		    printOnlyEffective);
	
      }

      inline int printMatrix(const char* prefix,
			     const bool printOnlyEffective = false){

	//Print description and dimension information
	return this->
	  print2DMatrixData
	  (prefix,
	   [this](const unsigned long i, //Function to calculate value and sigma
		  const std::array<unsigned long, dim>&) -> std::pair<double,double> {
	    return {data[i], sigma[i]};
	  },printOnlyEffective);	
      }

      //Read functions
      inline int read(std::istream& in){

	//Clear previous data
	clear();

	//Read data
	return this->loadData(data, sigma, in);
      }
      
    };

    template<class type, size_t dim = 1, class Grid = grids::RegularGrid<dim>>
    class measurement : public multiDimension<dim, Grid>{

      static_assert(dim <= maxDims,
		    "penred::measurements: "
		    "Maximum number of dimensions exceeded");
  
    private:

      std::vector<type> data;
      std::vector<type> data2;      
      std::vector<type> tmp;
      std::vector<unsigned long long> lastHist;

      void resetData(){
        //Resize vectors
        data.resize(this->totalBins());
        std::fill(data.begin(), data.end(), static_cast<type>(0));

        data2.resize(this->totalBins());
        std::fill(data2.begin(), data2.end(), static_cast<type>(0));

        tmp.resize(this->totalBins());
        std::fill(tmp.begin(), tmp.end(), static_cast<type>(0));

        lastHist.resize(this->totalBins());
        std::fill(lastHist.begin(), lastHist.end(), 0ull);        
      }
      
    public:

      template<class T, size_t D, class G> friend class measurement;
      
      static constexpr size_t dimensions = dim;

      //Constructors
      measurement(const measurement&) = default;
      measurement(measurement&&) = default;
      measurement& operator=(const measurement&) = default;
      measurement& operator=(measurement&&) = default;
      inline measurement(){
        clear();
      };

      //Destructor
      ~measurement() = default;
      
      //Get functions
      inline const std::vector<type>& readData() const { return data; }
      inline const std::vector<type>& readData2() const { return data2; }
      
      inline std::vector<type>& getData() { return data; }
      inline std::vector<type>& getData2() { return data2; }

      //Init functions
      template<size_t dimInit>
      inline int init(const std::array<unsigned long, dimInit>& nBinsIn,
                      const std::array<std::vector<double>, dimInit>& edgesIn){
	
        //Init dimensions
        int err = this->initDims(nBinsIn, edgesIn);
    	if(err != errors::SUCCESS)
          return err;

        resetData();
        return errors::SUCCESS;    
      }
      
      inline int init(const std::vector<unsigned long>& nBinsIn,
                      const std::vector<std::pair<double, double>>& limitsIn){
	
        //Init dimensions
        int err = this->initDims(nBinsIn, limitsIn);
    	if(err != errors::SUCCESS)
          return err;

        resetData();        
        return errors::SUCCESS;    
      }
      
      template<size_t dimInit>
      int init(const std::array<unsigned long, dimInit>& nBinsIn,
               const std::array<std::pair<double, double>, dimInit>& limitsIn){
	
        //Init dimensions
        int err = this->initDims(nBinsIn, limitsIn);
    	if(err != errors::SUCCESS)
          return err;
    
        resetData();
        return errors::SUCCESS;    
      }

      template<size_t dimInit>
      inline int init(const measurement<type, dimInit, Grid>& c){
        //Init dimensions
        int err = this->initDims(c);
    	if(err != errors::SUCCESS)
          return err;

        resetData();
        return errors::SUCCESS;
      }

      template<size_t binDims, size_t limitsDims>
      inline int initFromLists(const unsigned long(&nBinsIn)[binDims],
			       const std::pair<double, double>(&limitsIn)[limitsDims]){

	static_assert(binDims == limitsDims,
		      "Bins and limits dimensions mismatch.");

	//Create arrays
	std::array<unsigned long, binDims> auxBins;
	std::array<std::pair<double, double>, limitsDims> auxLimits;

	for(size_t i = 0; i < binDims; ++i){
	  auxBins[i] = nBinsIn[i];
	}
	for(size_t i = 0; i < limitsDims; ++i){
	  auxLimits[i] = limitsIn[i];
	}
	
	return init(auxBins,auxLimits);
	
      }

      inline int init(){
	std::array<unsigned long, 1> auxBins;
	std::array<std::pair<double, double>, 1> auxLimits;

	auxBins[0] = 1;
	auxLimits[0] = std::pair<double,double>(-1.0e35, 1.0e35);
	
	return init(auxBins, auxLimits);
      }

      //Clear function
      inline void clear(){
	init();	
	this->initHeaders();
      }

      //Measurement functions

      /**
       * @brief Tally a Monte Carlo score event into the corresponding grid bin.
       * 
       * @param pos D-dimensional coordinate vector.
       * @param value Score/weight to deposit.
       * @param hist Unique primary Monte Carlo history sequence ID.
       */      
      void add(const std::array<double, dim>& pos,
	       const type& value,
	       const unsigned long long hist){

	//Check limits
	for(size_t i = 0; i < dim; ++i){
	  if(pos[i] < this->grid.readLimits()[i].first || pos[i] >= this->grid.readLimits()[i].second){
	    return;
	  }
	}

	//Get indexes
	const std::array<unsigned long, dim> index = this->grid.findBin(pos);

	//Get global index
	unsigned long globIndex = this->getGlobalIndex(index);
      
	if(hist > lastHist[globIndex]){

	  //Update counters
	  data[globIndex] += tmp[globIndex];
	  data2[globIndex] += tmp[globIndex]*tmp[globIndex];

	  //Restart tmp counter
	  tmp[globIndex] = value;

	  //Update last hist
	  lastHist[globIndex] = hist;
	}else{
	  tmp[globIndex] += value;
	}
      }

      int add(const measurement<type,dim,Grid>& toAdd){

        //Check number of bins
        if(!this->grid.sameBins(toAdd.grid)){
          return errors::DIMENSION_MISMATCH;
        }

        for(size_t i = 0; i < this->totalBins(); ++i){
          data[i]  += toAdd.data[i];
          data2[i] += toAdd.data2[i];
        }

        return errors::SUCCESS;
      }

      /**
       * @brief Forces uncommitted temporary history scores into primary accumulators.
       *        Must be called at the end of simulation processing and before extracting results.
       */      
      void flush(){
	for(unsigned long i = 0; i < this->totalBins(); ++i){
	  //Skip empty bins
	  if(lastHist[i] == 0){continue;}

	  //Update counters
	  data[i] += tmp[i];
	  data2[i] += tmp[i]*tmp[i];

	  //Reset tmp counter
	  tmp[i] = static_cast<type>(0);

	  //Reset last history to avoid recounting
	  lastHist[i] = 0;      
	}
      }

      void results(const unsigned long long nhists, results<type, dim, Grid>& res) const {

        res.init(this->grid.nBins, this->grid.getInitEdges());

        res.description = this->description;
        res.title = this->title;

        //Set headers
        for(size_t idim = 0; idim < dim; ++idim){
          res.setDimHeader(idim, this->headers[idim]);
        }
        res.setValueHeader(this->headers[dim]);
        res.setSigmaHeader(this->headers[dim+1]);
	
        //Calculate normalization factor
        const double factor = 1.0/static_cast<double>(nhists);
    
        for(unsigned long i = 0; i < this->totalBins(); ++i){

          //Calculate resulting value and error
          const double q = data[i]*factor;
          double sigma = data2[i]*factor - q*q;
          if(sigma > 0.0){
            sigma = sqrt(sigma*factor);
          }
          else{
            sigma = 0.0;
          }

          res.data[i] = q;
          res.sigma[i] = sigma;
        }
      }

      double errorRel(const unsigned long long nhists) const {
	
	//Calculate normalization factor
	const double factor = 1.0/static_cast<double>(nhists);

	unsigned long nonZero = 0;
	double meanErel = 0.0;
	for(unsigned long i = 0; i < this->totalBins(); ++i){

	  //Calculate resulting value and error
	  if(data[i] != 0.0){

	    //Increase non zero bins counter
	    ++nonZero;
	    
	    const double q = data[i]*factor;
	    double sigma = data2[i]*factor - q*q;
	    if(sigma > 0.0){
	      sigma = sqrt(sigma*factor);
	      meanErel += sigma/q;
	    }
	  }
	}

	if(nonZero > 0)
	  meanErel /= static_cast<double>(nonZero);
	else
	  meanErel = 1.0e35;
	
	return meanErel;
      }

      //Cumulative function
      measurement<type,dim,Grid> cumulative() const {

	//Generates a cumulative measurement with the last dimension

	//Get and check the number of bins for the last dimension
	unsigned long nBinsLastDim = this->getNBins(dim-1);
	if(nBinsLastDim < 2)
	  return *this;

	//Calculate the number of bins in previous dimensions
	size_t nBinsPrevDim = this->grid.binsPerIncrement[dim-1];

	//Copy the original measurement
	measurement<type,dim,Grid> out = *this;
	//Flush data to ensure consistency
	out.flush();

	//Iterate over all bins in last dimension
	for(unsigned long i = 1; i < nBinsLastDim; ++i){
	  const size_t iFirst = i * nBinsPrevDim;
	  const size_t iFirstPrev = (i-1) * nBinsPrevDim;
	  //Iterate over bins within the same last dimension bin
	  for(size_t j = 0; j < nBinsPrevDim; ++j){
	    //Add the value from the previous last dimension bin
	    out.data[iFirst + j] += out.data[iFirstPrev + j];
	    out.data2[iFirst + j] += out.data2[iFirstPrev + j];
	  }
	}

	//Return the cumulative measurement
	return out;
      }
      

      //Print functions
      inline void print(FILE* fout,
			const unsigned long long nhists,
			const unsigned nSigma,
			const bool printCoordinates,
			const bool printBinNumber,
			const bool printOnlyEffective = false) const {

	//Calculate normalization factor
	const double factor = 1.0/static_cast<double>(nhists);

	//Print description and dimension information
	this->
	  printData(fout,
		    [this, factor] //Function to calculate value and sigma
		    (const unsigned long i, //Global index
		     const std::array<unsigned long, dim>&) -> std::pair<double,double> {

		      //Print value information and error
		      const double q = data[i]*factor;
		      double sigma = data2[i]*factor - q*q;
		      if(sigma > 0.0){
			sigma = sqrt(sigma*factor);
		      }
		      else{
			sigma = 0.0;
		      }

		      return {q, sigma};
		    },
		    nSigma,
		    printCoordinates,
		    printBinNumber,
		    printOnlyEffective);
	
      }

      inline void print(FILE* fout,
			const unsigned long long nhists,
			const double* binFactors,
			const unsigned nSigma,
			const bool printCoordinates,
			const bool printBinNumber,
			const bool printOnlyEffective = false) const {

	//Calculate normalization factor
	const double factor = 1.0/static_cast<double>(nhists);

	//Print description and dimension information
	this->
	  printData(fout,
		    [this, factor, binFactors] //Function to calculate value and sigma
		    (const unsigned long i, //Global index
		     const std::array<unsigned long, dim>&) -> std::pair<double,double> {

		      //Print value information and error
		      double binFactor = binFactors[i];
		      const double q = data[i]*factor;
		      double sigma = data2[i]*factor - q*q;
		      if(sigma > 0.0){
			sigma = sqrt(sigma*factor);
		      }
		      else{
			sigma = 0.0;
		      }

		      return {q*binFactor, sigma*binFactor};
		    },
		    nSigma,
		    printCoordinates,
		    printBinNumber,
		    printOnlyEffective);
	
      }

    };


    // Define type traits to detect results
    template <typename>
    struct is_results : std::false_type {};

    template <typename T, size_t dim, class G>
    struct is_results<results<T, dim, G>> 
      : std::true_type {
      using value_type = T;
      static constexpr size_t dimension = dim;
      using grid_type = G;
    };

    // ++ Traits to detect vectors
    template<typename T>
    struct is_vector : std::false_type {};

    // Specialization for std::vector (matches any allocator)
    template<typename T, typename Alloc>
    struct is_vector<std::vector<T, Alloc>> : std::true_type {};

    // ++ Traits to extract vector type
    template<typename T>
    struct vector_value_type;

    // Specialization for std::vector
    template<typename T, typename Alloc>
    struct vector_value_type<std::vector<T, Alloc>> {
      using type = T;
    };

    // Alias
    template<typename T>
    using vector_value_type_t = typename vector_value_type<T>::type;
    
  } //namespace measurements

  namespace transforms{

    template<class T>
    struct Translation{
      vector3D<T> vector;

      constexpr Translation() :
	vector(static_cast<T>(0),static_cast<T>(0),static_cast<T>(0))
      {}

      constexpr Translation(const T(&v)[3]) :
	vector(v[0],v[1],v[2]) {}

      constexpr Translation(const vector3D<T>& v) :
	vector(v) {}

      constexpr Translation(const T x, const T y, const T z) :
	vector(x,y,z) {}
      
      static inline const Translation<T>& identity(){
	static constexpr const Translation<T> i;
	return i;
      }

      inline void apply(T(&v)[3]) const {
	v[0] += vector.x;
	v[1] += vector.y;
	v[2] += vector.z;
      }
      inline void apply(vector3D<T>& v) const {
	v += vector;
      }
      inline void apply(triangle<T>& t) const {
	t.v1 += vector;
	t.v2 += vector;
	t.v3 += vector;
      }
      inline void applyInv(T(&v)[3]) const {
	v[0] -= vector.x;
	v[1] -= vector.y;
	v[2] -= vector.z;
      }
      inline void applyInv(vector3D<T>& v) const {
	v -= vector;
      }
      inline void applyInv(triangle<T>& t) const {
	t.v1 -= vector;
	t.v2 -= vector;
	t.v3 -= vector;
      }
      
      inline Translation<T> lerp(const Translation<T>& next,
				 double factor) const {
	return Translation<T>(vector.lerp(next.vector, factor));
      }

      inline std::string stringify() const{
	return vector.stringify();
      }
    };

    template<class T>
    struct Rotation{
      
      Quaternion<T> quaternion;

      constexpr Rotation(){}
      
      constexpr Rotation(const Quaternion<T>& q) :
	quaternion(q) {}

      static inline const Rotation<T>& identity(){
	static constexpr const Rotation<T> i;
	return i;
      }

      inline void apply(T(&v)[3]) const {
	quaternion.rotate(v);
      }
      inline void apply(vector3D<T>& v) const {
	quaternion.rotate(v);
      }
      inline void apply(triangle<T>& t) const {
	apply(t.v1);
	apply(t.v2);
	apply(t.v3);
      }
      inline void applyInv(T(&v)[3]) const {
	quaternion.conjugate().rotate(v);
      }
      inline void applyInv(vector3D<T>& v) const {
	quaternion.conjugate().rotate(v);
      }
      inline void applyInv(triangle<T>& t) const {
	applyInv(t.v1);
	applyInv(t.v2);
	applyInv(t.v3);
      }
      
      inline Rotation<T> slerp(const Rotation<T>& next, double factor) const {
	Rotation<T> mid;
	mid.quaternion = this->quaternion.slerp(next.quaternion, factor);
	return mid;
      }

      inline std::string stringify() const{
	return quaternion.stringify();
      }
    };
    
    template<class I, class T>
    struct Keyframe{
      I frame;
      Rotation<T> rotation;
      Translation<T> translation;

      static constexpr const I MinFrame = std::numeric_limits<I>::min();
      static constexpr const I MaxFrame = std::numeric_limits<I>::max();

      enum interpolation{
	LINEAR = 0,
	BEZIER,
      };
      
      //Bezier curves
      
      //Left handlers
      std::array<std::pair<I,T>, 3> lTransHandlers;

      //Right handlers
      std::array<std::pair<I,T>, 3> rTransHandlers;

      unsigned interpolationMode;
      
      constexpr Keyframe() : frame(static_cast<I>(0)),
			     lTransHandlers{{{MinFrame, static_cast<T>(0)},
					     {MinFrame, static_cast<T>(0)},
					     {MinFrame, static_cast<T>(0)}}},
			     rTransHandlers{{{MaxFrame, static_cast<T>(0)},
					     {MaxFrame, static_cast<T>(0)},
					     {MaxFrame, static_cast<T>(0)}}},
			     interpolationMode(LINEAR)
      {}
      constexpr Keyframe(const I vIn) : frame(vIn),
					lTransHandlers{{{MinFrame, static_cast<T>(0)},
							{MinFrame, static_cast<T>(0)},
							{MinFrame, static_cast<T>(0)}}},
					rTransHandlers{{{MaxFrame, static_cast<T>(0)},
							{MaxFrame, static_cast<T>(0)},
							{MaxFrame, static_cast<T>(0)}}},
					interpolationMode(LINEAR)
      {}

      static inline const Keyframe<I,T>& identity(){
	static constexpr const Keyframe<I,T> i;
	return i;
      }
      
      static inline const Keyframe<I,T> identity(const I frameIn){
	Keyframe<I,T> i = identity();
	i.frame = frameIn;
	return i;
      }
      
      inline friend bool operator< (const Keyframe<I, T>& l, const Keyframe<I, T>& r){
	return l.frame < r.frame;
      }      
      inline friend bool operator> (const Keyframe<I, T>& l, const Keyframe<I, T>& r){
	return l.frame > r.frame;
      }
      inline friend bool operator<=(const Keyframe<I, T>& l, const Keyframe<I, T>& r){
	return l.frame <= r.frame;
      }
      inline friend bool operator>=(const Keyframe<I, T>& l, const Keyframe<I, T>& r){
	return l.frame >= r.frame;
      }

      inline friend bool operator< (const Keyframe<I, T>& l, const T& r){
	return l.frame < r;
      }      
      inline friend bool operator> (const Keyframe<I, T>& l, const T& r){
	return l.frame > r;
      }
      inline friend bool operator<=(const Keyframe<I, T>& l, const T& r){
	return l.frame <= r;
      }
      inline friend bool operator>=(const Keyframe<I, T>& l, const T& r){
	return l.frame >= r;
      }      

      inline void apply(T(&v)[3]) const {
	rotation.apply(v);
	translation.apply(v);
      }
      inline void apply(vector3D<T>& v) const {
	rotation.apply(v);
	translation.apply(v);
      }
      inline void apply(triangle<T>& t) const {
	rotation.apply(t);
	translation.apply(t);
      }
      template<class ElementClass>
      inline void applyContainer(container<ElementClass, T>& c, const T threshold) const {
	//Transform each element
	for(ElementClass& e : c.elements){
	  apply(e);
	}
	//Resize bounding box
	c.fit(threshold);
      }
      
      inline void applyInv(T(&v)[3]) const {
	translation.applyInv(v);
	rotation.applyInv(v);
      }
      inline void applyInv(vector3D<T>& v) const {
	translation.applyInv(v);
	rotation.applyInv(v);
      }
      inline void applyInv(triangle<T>& t) const {
	translation.applyInv(t);
	rotation.applyInv(t);
      }
      template<class ElementClass>
      inline void applyContainerInv(container<ElementClass, T>& c, const T threshold) const {
	//Transform each element
	for(ElementClass& e : c.elements){
	  applyInv(e);
	}
	//Resize bounding box
	c.fit(threshold);
      }
      
      inline Keyframe<I, T> linearInterpolate(const Keyframe<I, T>& next, I midFrame) const {
	
	const double df = static_cast<double>(next.frame) - static_cast<double>(this->frame);
	const double t = (static_cast<double>(midFrame) - static_cast<double>(this->frame))/df;
	
	Keyframe<I, T> mid;
	mid.frame = midFrame;
	mid.rotation    = this->rotation.slerp(next.rotation, t);
	mid.translation = this->translation.lerp(next.translation, t);
	return mid;
      }

      static inline I bezierFrame(const double t,
				  const I f0,
				  const I f0r,
				  const I f1l,
				  const I f1) {

	const double tm1 = 1.0-t;
	const double tm1_2 = tm1*tm1;
	const double tm1_3 = tm1*tm1_2;
	
	const double t2 = t*t;
	const double t3 = t2*t;

	return tm1_3*f0 + 3.0*tm1_2*t*f0r + 3.0*tm1*t2*f1l + t3*f1;
      }

      static inline T bezierValue(const double t,
				  const T v0,
				  const T v0r,
				  const T v1l,
				  const T v1) {

	const double tm1 = 1.0-t;
	const double tm1_2 = tm1*tm1;
	const double tm1_3 = tm1*tm1_2;
	
	const double t2 = t*t;
	const double t3 = t2*t;

	return tm1_3*v0 + 3.0*tm1_2*t*v0r + 3.0*tm1*t2*v1l + t3*v1;
      }      

      static inline T bezierFrameValue(const I frame,
				       const std::pair<I,T> kf0,
				       const std::pair<I,T> kf0r,
				       const std::pair<I,T> kf1l,
				       const std::pair<I,T> kf1){

	if(frame <= kf0.first + 0.001)
	  return kf0.second;
	if(frame + 0.001 >= kf1.first)
	  return kf1.second;

	//Ensure handlers are within range
	if(kf0r.first < kf0.first || kf1l.first > kf1.first){
	  //Non valid handlers, perform a linear interpolation
	  const double df = static_cast<double>(kf1.first) - static_cast<double>(kf0.first);
	  const double t = (static_cast<double>(frame) - static_cast<double>(kf0.first))/df;
	  
	  return kf0.second * (1.0-t) + kf1.second * t;
	}

	double t0 = 0.0;
	double t1 = 1.0;
	double t;

	for(size_t i = 0; i < 10; ++i){
	  t = (t0 + t1)*0.5;
	  const I f = bezierFrame(t, kf0.first, kf0r.first, kf1l.first, kf1.first);
	  if(f < frame)
	    t0 = t;
	  else
	    t1 = t;
	}
	t = (t0 + t1)*0.5;
	return bezierValue(t, kf0.second, kf0r.second, kf1l.second, kf1.second);
      }

      Keyframe<I, T> interpolate(const Keyframe<I, T>& next,
				 I midFrame) const {

	//Interpolate between this and the "next" keyframe depending on the selected
	//interpolation mode (Linear or Bezier). Notice that rotation is always interpolated
	//using slerp

	//Check interpolation mode
	if(interpolationMode == LINEAR || next.interpolationMode == LINEAR){
	  return linearInterpolate(next, midFrame);
	}else{

	  //Create the result keyframe
	  Keyframe<I, T> result;
	  result.frame = midFrame;	  

	  //Apply bezier interpolation component by component

	  // + Translation
	  result.translation.vector.x =
	    bezierFrameValue(midFrame,
			     {this->frame, this->translation.vector.x},
			     rTransHandlers[0],
			     next.lTransHandlers[0],
			     {next.frame, next.translation.vector.x});
	  result.translation.vector.y =
	    bezierFrameValue(midFrame,
			     {this->frame, this->translation.vector.y},
			     rTransHandlers[1],
			     next.lTransHandlers[1],
			     {next.frame, next.translation.vector.y});
	  result.translation.vector.z =
	    bezierFrameValue(midFrame,
			     {this->frame, this->translation.vector.z},
			     rTransHandlers[2],
			     next.lTransHandlers[2],
			     {next.frame, next.translation.vector.z});

	  // + Rotation
	  const double df = static_cast<double>(next.frame) - static_cast<double>(this->frame);
	  const double t = (static_cast<double>(midFrame) - static_cast<double>(this->frame))/df;
	  result.rotation = this->rotation.slerp(next.rotation, t);

	  return result;
	}
      }

      bool parse(std::istream& is){

	//Check the input stream
	if(!is)
	  return false;

	//Read the next non empty line
	std::string line;
	while(std::getline(is, line)) {
	  line = trim(line);
	  if(line.size() > 0){

	    //Read data
	    std::istringstream iss(line);

	    // Mandatory data (frame, translation, rotation quaternion)
	    double v, tx, ty, tz, qw, qx, qy, qz;
	    iss >> v >> tx >> ty >> tz >> qw >> qx >> qy >> qz;

	    if(!iss){
	      //Unable to read mandatory data
	      return false;
	    }

	    //Check if bezier curves are provided

	    // Translation X
	    double ltx_f, ltx_v, rtx_f, rtx_v;
	    iss >> ltx_f >> ltx_v >> rtx_f >> rtx_v;

	    // Translation Y
	    double lty_f, lty_v, rty_f, rty_v;
	    iss >> lty_f >> lty_v >> rty_f >> rty_v;

	    // Translation Z
	    double ltz_f, ltz_v, rtz_f, rtz_v;
	    iss >> ltz_f >> ltz_v >> rtz_f >> rtz_v;
	    
	    //Save data
	    frame = static_cast<I>(v);
	    translation = Translation<T>({
		static_cast<T>(tx),
		static_cast<T>(ty),
		static_cast<T>(tz)});
	    rotation.quaternion = Quaternion<T>({
		static_cast<T>(qw),
		static_cast<T>(qx),
		static_cast<T>(qy),
		static_cast<T>(qz)});
	    rotation.quaternion.normalize();

	    if(iss){
	      //Bezier curve values read
	      interpolationMode = BEZIER;
	      lTransHandlers = {{
		  {ltx_f, ltx_v},
		  {lty_f, lty_v},
		  {ltz_f, ltz_v}
		}};
	      rTransHandlers = {{
		  {rtx_f, rtx_v},
		  {rty_f, rty_v},
		  {rtz_f, rtz_v}
		}};
	    }
	    else{
	      interpolationMode = LINEAR;
	    }
	    

	    //Return success
	    return true;
	  }
	}
	// No data found
	return false;	
      }

      inline std::string stringify() const{
	std::string result =
	  "Frame: " + std::to_string(frame) +
	  (interpolationMode == LINEAR ? ", T(L): " : ", T(B): ") +
	  translation.stringify() +
	  ", R: " + rotation.stringify();
	return result;
      }
    };

    template<class I, class T>
    struct KeyframeComparator {
      using is_transparent = void;  // Enables heterogeneous lookup
    
      bool operator()(const Keyframe<I,T>& lhs, const Keyframe<I,T>& rhs) const {
	return lhs.frame < rhs.frame;
      }
    
      bool operator()(const Keyframe<I,T>& lhs, T rhs) const {
	return lhs.frame < rhs;
      }
    
      bool operator()(T lhs, const Keyframe<I,T>& rhs) const {
	return lhs < rhs.frame;
      }
    };
    
    template<class I, class T>
    class Animation{
    private:
      vector3D<T> origin;
      std::set<Keyframe<I, T>, KeyframeComparator<I,T>> keyframes;
      
    public:

      inline void clear(){ keyframes.clear(); }
      inline bool empty() const { return keyframes.empty(); }
      inline size_t size() const { return keyframes.size(); }
      inline T init() const {
	if(empty())
	  return std::numeric_limits<T>::min();
	return keyframes.cbegin()->frame;
      }
      inline T end() const {
	if(empty())
	  return std::numeric_limits<T>::max();
	return std::prev(keyframes.cend())->frame;
      }

      inline size_t parse(std::istream& is){

	//Clear previous animation
	keyframes.clear();
	
	if(!is)
	  return 0;

	//Read the next non empty line to extract object origin
	std::string line;
	while(std::getline(is, line)) {
	  line = trim(line);
	  if(line.size() > 0){
	    
	    //Read data
	    std::istringstream iss(line);

	    iss >> origin.x >> origin.y >> origin.z;

	    if(!iss){
	      //Unable to read origin
	      return 0;
	    }
	    break;
	  }
	}
      
	//Read keyframes
	Keyframe<I, T> keyframe;
	while(keyframe.parse(is)){
	  //Save keyframe
	  keyframes.insert(keyframe);
	}

	//Return the number of read keyframes
	return keyframes.size();    
      }
      
      Keyframe<I, T> getKeyframe(const I frame) const {

	if(keyframes.size() == 0)
	  return Keyframe<I, T>::identity(frame);

	//Ensure the frame is not before the first keyframe
	if(frame < keyframes.cbegin()->frame)
	  return Keyframe<I, T>::identity(frame);

	//Check if a single frame is provided
	if(keyframes.size() == 1){
	  Keyframe<I, T> kf = *keyframes.cbegin();
	  kf.frame = frame;
	  return kf;
	}

	//Find the bound element for this frame
	const auto top = keyframes.lower_bound(frame);
	//Check if a bound keyframe is found for this frame
	if(top == keyframes.cend()){
	  //frame is out of range, return the last keyframe
	  Keyframe<I, T> kf = *std::prev(keyframes.cend());
	  kf.frame = frame;
	  return kf;
	}

	//Check if a previous keyframe is stored
	if(top == keyframes.cbegin()){
	  //No previous keyframe exists, return the first keyframe
	  Keyframe<I, T> kf = *keyframes.cbegin();
	  kf.frame = frame;
	  return kf;
	}

	//Get the previous keyframe
	const auto low = std::prev(top);

	//Interpolate the keyframe
	return low->interpolate(*top, frame);
      }
      
      inline Rotation<T> getRotation(const I frame) const {
	return getKeyframe(frame).rotation;
      }

      inline Translation<T> getTranslation(const I frame) const {
	return getKeyframe(frame).translation;
      }

      inline void apply(const I frame, vector3D<T>& v) const {
	v -= origin;
	getKeyframe(frame).apply(v);
	v += origin;
      }
      inline void apply(const I frame, T(&v)[3]) const {
	v[0] -= origin.x;
	v[1] -= origin.y;
	v[2] -= origin.z;
	getKeyframe(frame).apply(v);
	v[0] += origin.x;
	v[1] += origin.y;
	v[2] += origin.z;
      }
      inline void apply(const I frame, vector3D<T>& pos, vector3D<T>& dir) const {
	//Get keyframe
	const Keyframe<I, T> kf = getKeyframe(frame);

	//Transform position
	pos -= origin;
	kf.apply(pos);
	pos += origin;

	//Transform direction
	kf.rotation.apply(dir);
      }
      
      inline void applyInv(const I frame, vector3D<T>& v) const {
	v -= origin;
	getKeyframe(frame).applyInv(v);
	v += origin;
      }
      inline void applyInv(const I frame, T(&v)[3]) const {	
	v[0] -= origin.x;
	v[1] -= origin.y;
	v[2] -= origin.z;
	getKeyframe(frame).applyInv(v);
	v[0] += origin.x;
	v[1] += origin.y;
	v[2] += origin.z;
      }

      inline void applyInv(const I frame, vector3D<T>& pos, vector3D<T>& dir) const {
	//Get keyframe
	const Keyframe<I, T> kf = getKeyframe(frame);

	//Transform position
	pos -= origin;
	kf.applyInv(pos);
	pos += origin;

	//Transform direction
	kf.rotation.applyInv(dir);
      }

      inline std::string stringify(const size_t spaces = 0) const{
	std::string result;
	if(spaces > 0){
	  for(auto it = keyframes.cbegin(); it != keyframes.cend(); ++it){
	    result += std::string(spaces, ' ') + it->stringify() + "\n";
	  }
	}
	else{
	  for(auto it = keyframes.cbegin(); it != keyframes.cend(); ++it){
	    result += it->stringify() + "\n";
	  }
	}
	return result;
      }      
    };
    
  } //namespace transforms
  
} //namespace penred

#endif
