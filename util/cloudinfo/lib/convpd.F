	  SUBROUTINE CONVPD(iidir,pixel,line,long,lat,iret)
c
c	------------------------------------------------
c
c	Pixel/geographical conversion in double precision
c
c	Routine written by R. Bowen, ESOC
c
c	Explanation
c	Finds the geographical location on the surface o
C        F an oblate earth
c	in geodetic coordinates of a pixel in the meteosat reference image
c	and vice - versa.
c
c 	Although the outside communication is in real*4 values all the
c	internal work is performed in double precision.
c
c	The subroutine has a reversible accurace of better than 
c	0.0005 pixels	
c
c	Arguments
c	iidir 	input	int	+1 = reference --> geographical
c				-1 = geographical position
c	pixel	I or O	real	pixel column position (1-2500)
c	line	I or O	real 	pixel row position (1-2500)
c	long 	O or I 	real	longitude in degrees
c	lat	O or I	real 	latitude in degrees
c	iret	output	int	 0 = conversion completed
c				+1 = point not on surface or earth 	
c				-1 = direction no clear
c
c	Parameters
c	Some of the internal parameters signifantly affect the results
c	pi
c	equatorial radius of earth (km)
c	polar radius of earth (km)
c	distance form satelite to earth centre of gravity (km)
c
c	----------------------------------------------------------------

	real*4	pixel,line,lat,long
	integer*4	iidir,iret

	real*8	r(3),rnorm,rl,rlat,rlong
	real*8	alpha,beta,sina,sinb,consa,cosb,a,b,discr
	real*8 	qn,re2,rp2,rep2,rpe2,re2h2,epsi2
	real*8	rxy,fact,fpi180
c
	real*8	dpi/    3.141592653589793 D 0/
	real*8	re / 6378.169             D 0/
	real*8	rp / 6356.5838            D 0/
	real*8	h  /42164.                D 0/
c
c
	fpi180 	= dpi / 180.0 D 0
	fact	= 180.0 D 0 / dpi
	re2	= re * re
	rp2	= rp * rp
	rep2	= re2 / rp2
	rpe2  	= rp2 / re2
	re2h2	= re2 - h*h
	epsi2	= (re2 - rp2) / re2
	qn 	= 4.0 D -5 * dpi
	
	if (iidir.eq.1)then
c
c	pixel to lat/long
c
	   alpha= qn * (pixel + 1171 - 1250.5)
	   beta	= qn * (line  + 2183 - 1250.5)
	   sina	= dsin (alpha)
	   sinb	= dsin (beta)
	   cosa	= dcos (alpha)
	   cosb	= dcos (beta)
	   a = cosb * cosb + rep2 * sinb * sinb
	   b = cosa * cosb * h
	   discr = b*b + a * re2h2
c
c          check visibility ( if pixel on earth)
c
	   if (discr.lt.0.0D0) then 
	   	iret = 1
		long = 0.0
		lat = 0.0
	   else
		iret = 0
		rnorm = (b - dsqrt (discr)) / a
		r(1)  = h - rnorm * cosa * cosb
		r(2)  =   - rnorm * sina * cosb
		r(3)  =     rnorm * sinb
		rl = dsqrt (r(1)*r(1) + r(2)*r(2) + r(3)*r(3))
		if (rl.gt.0.0D0) then
		   rxy = dsqrt (r(1)*r(1) + r(2)*r(2))
c		   avoid trouble around pi/2
		   if (dabs(r(1))/rl .gt. 1.0D-16) then
		     rlong = datan (r(2)/r(1)) 
		   else
		     rlong = dpi / 2.0 D0
		   endif
		   if (r(1) .lt. 0.0D0) rlong = rlong + dsign(dpi,r(2))
c		   avoid trouble around pi/2
		   if (rxy/rl .gt. 1.0D-16) then
		     rlat = datan (r(3)*rep2/rxy)
		   else
		     rlat = dsign((dpi/2.0D0),r(3))
		     rlong = 0.0D0
		   endif
		else
		   rlat  = 0.0D0
		   rlong = 0.0D0
 		endif
	        lat  = fact * rlat
		long = fact * rlong
	    endif

	else if (iidir.eq.-1) then

c	lat/long to pixel

   	   rlat	= fpi180 * lat
	   rlong= fpi180 * long
	   rlat	= datan(dtan(rlat) * rpe2)
	   cosb	= dcos (rlat)
	   sinb	= dsin (rlat)
	   sina	= dsin (rlong)
	   cosa	= dcos (rlong)
	   rl	= rp/dsqrt(1.0D0 - epsi2 * cosb * cosb)
	   r(1)	= h - rl * cosb * cosa
	   r(2)	=   - rl * cosb * sina
	   r(3) =     rl * sinb 
	   rnorm= dsqrt( r(1)*r(1) + r(2)*r(2) + r(3)*r(3) )
	   alpha= datan(r(2)/r(1))
	   sina	= dsin (alpha)
	   cosa	= dcos (alpha)
	   sinb	= r(3) / rnorm
	   beta	= dasin (sinb)
	   cosb	= dcos(beta)
	   a	= cosb * cosb + rep2 * sinb * sinb
	   b	= cosa * cosb * h
	   discr= b - a * rnorm

c	   check visibility
	   if (discr.lt.0.0D0) then
	      iret = 1
	      pixel = 0.0
	      line = 0.0
	   else
	      iret = 0
	      pixel= alpha/ qn + 1250.5D0 - 1171
	      line = beta / qn + 1250.5D0 - 2183
	   endif
	else
c	direction not a valid one
	   iret = -1
	endif
c
	
        return
        end
C
