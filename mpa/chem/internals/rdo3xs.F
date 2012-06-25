!     ######spl
      SUBROUTINE rdo3xs(nw,wl,xso3,s226,s263,s298)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK


      IMPLICIT NONE
C_________________________________________________
Cks:   INCLUDE 'params' has been inserted here
C_________________________________________________
C BROADLY USED PARAMETERS:
C_________________________________________________
C i/o file unit numbers
      INTEGER kout, kin 
C output
      PARAMETER(kout=6)
C input
      PARAMETER(kin=78)
C_________________________________________________
C altitude, wavelength grids
      INTEGER kz, kw
C altitude
      PARAMETER(kz=151)
C wavelength
      PARAMETER(kw=150)
C_________________________________________________
C number of weighting functions
      INTEGER ks, kj
C  wavelength dependent
      PARAMETER(ks=40)
C  wavelength and altitude dependent
      PARAMETER(kj=50)

C delta for adding points at beginning or end of data grids
      REAL deltax
      PARAMETER (deltax = 1.E-4)

C some constants...

C pi:
      REAL pi
      PARAMETER(pi=3.1415926535898)

C radius of the earth:
      REAL radius
      PARAMETER(radius=6.371E+3)

C largest number of the machine:
      REAL largest
      PARAMETER(largest=1.E+36)
C_________________________________________________

      INTEGER kdata
      PARAMETER(kdata=1000)

C input: (altitude working grid)
      INTEGER nw
      REAL wl(kw)

C output:
C ozone absorption cross section at three different 
C temperatures: 226, 263, 298 Kelvin.  Can interpolate
C to different temperatures. Units are cm2 molecule-1

      REAL xso3(kw), s226(kw),s263(kw),s298(kw)

C local:
      REAL x1(kdata),x2(kdata),x3(kdata)
      REAL y1(kdata),y2(kdata),y3(kdata)
      REAL yg(kw)
      REAL a1, a2, dum
      INTEGER ierr
      INTEGER i, iw, n, idum, n1, n2, n3

      character*40 fil

C_______________________________________________________________________


C*********** from WMO 1985 Ozone Assessment
C from 175.439 to 847.500 nm
C use value at 273 K

      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('RDO3XS',0,ZHOOK_HANDLE)
      fil = 'DATAE1/wmo85'
      OPEN(UNIT=kin,FILE='DATAE1/wmo85',STATUS='old')
      DO 11, i = 1, 3
         read(kin,*)
   11 CONTINUE
      n = 158
      DO 12, i = 1, n
         READ(kin,*) idum, a1, a2, dum, dum, dum, dum, y1(i)
         x1(i) = (a1+a2)/2.
   12 CONTINUE
      CLOSE (kin)

      CALL addpnt(x1,y1,kdata,n,x1(1)*(1.-deltax),0.)
      CALL addpnt(x1,y1,kdata,n,          0.,0.)
      CALL addpnt(x1,y1,kdata,n,x1(n)*(1.+deltax),0.)
      CALL addpnt(x1,y1,kdata,n,      1.e+38,0.)
      CALL ch_inter2(nw,wl,yg,n,x1,y1,ierr)
      IF (ierr .NE. 0) THEN
         WRITE(*,*) ierr, fil
         STOP
      ENDIF
            
      DO 13, iw = 1, nw-1
         xso3(iw) = yg(iw)
   13 CONTINUE

C************ ozone absorption cross sections:
C For Hartley aand Huggins bands, use temperature-dependent values from
C Molina, L. T., and M. J. Molina, Absolute absorption cross sections
C of ozone in the 185- to 350-nm wavelength range,
C J. Geophys. Res., vol. 91, 14501-14508, 1986.

      fil = 'DATAE1/O3/O3.molina.abs'
      OPEN(UNIT=kin,FILE='DATAE1/O3/O3.molina.abs',STATUS='old')
      DO 14, i = 1, 5
         READ(kin,*)
   14 CONTINUE

      n1 = 220
      n2 = 220
      n3 = 220
      DO 15, i = 1, n1
         READ(kin,*) x1(i), y1(i), y2(i), y3(i)
         x2(i) = x1(i)
         x3(i) = x1(i)
   15 CONTINUE
      CLOSE (kin)

      CALL addpnt(x1,y1,kdata,n1,x1(1)*(1.-deltax),0.)
      CALL addpnt(x1,y1,kdata,n1,           0.,0.)
      CALL addpnt(x1,y1,kdata,n1,x1(n1)*(1.+deltax),0.)
      CALL addpnt(x1,y1,kdata,n1,       1.e+38,0.)
      CALL ch_inter2(nw,wl,yg,n1,x1,y1,ierr)
      IF (ierr .NE. 0) THEN
         WRITE(*,*) ierr, fil
         STOP
      ENDIF
            
      DO 16, iw = 1, nw-1
         s226(iw) = yg(iw)*1.E-20
   16 CONTINUE

      CALL addpnt(x2,y2,kdata,n2,x2(1)*(1.-deltax),0.)
      CALL addpnt(x2,y2,kdata,n2,           0.,0.)
      CALL addpnt(x2,y2,kdata,n2,x2(n2)*(1.+deltax),0.)
      CALL addpnt(x2,y2,kdata,n2,       1.e+38,0.)
      CALL ch_inter2(nw,wl,yg,n2,x2,y2,ierr)
      IF (ierr .NE. 0) THEN
         WRITE(*,*) ierr, fil
         STOP
      ENDIF
      DO 17, iw = 1, nw-1
         s263(iw) = yg(iw)*1.E-20
   17 CONTINUE

      CALL addpnt(x3,y3,kdata,n3,x3(1)*(1.-deltax),0.)
      CALL addpnt(x3,y3,kdata,n3,           0.,0.)
      CALL addpnt(x3,y3,kdata,n3,x3(n3)*(1.+deltax),0.)
      CALL addpnt(x3,y3,kdata,n3,       1.e+38,0.)
      IF (ierr .NE. 0) THEN
         WRITE(*,*) ierr, fil
         STOP
      ENDIF
      CALL ch_inter2(nw,wl,yg,n3,x3,y3,ierr)
      IF (ierr .NE. 0) THEN
         WRITE(*,*) ierr, fil
         STOP
      ENDIF
                  
      DO 18, iw = 1, nw-1
         s298(iw) = yg(iw)*1.E-20
   18 CONTINUE


C_______________________________________________________________________

      IF (LHOOK) CALL DR_HOOK('RDO3XS',1,ZHOOK_HANDLE)
      RETURN
      END
