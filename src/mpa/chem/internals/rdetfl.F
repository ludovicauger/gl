!     ######spl
      SUBROUTINE rdetfl(nw,wl,f)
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

      integer kdata
      parameter(kdata=20000)

C input: (wavelength grid)
      INTEGER nw
      REAL wl(kw)
      INTEGER iw

C output: (extra terrestrial solar flux)
      REAL f(kw)

C INTERNAL:

C work arrays for input data files:

      CHARACTER*40 fil
      REAL x1(kdata), x2(kdata)
      REAL y1(kdata), y2(kdata)
      INTEGER nhead, n, i, ierr

C data gridded onto wl(kw) grid:

      REAL yg1(kw)
      REAL yg2(kw)

      REAL hc
      PARAMETER(hc = 6.62E-34 * 2.998E8)

C_______________________________________________________________________
C simple files are read and interpolated here in-line. Reading of 
C more complex files may be done with longer code in a read#.f subroutine.

C****** SUSIM irradiance 

      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('RDETFL',0,ZHOOK_HANDLE)
      fil = 'DATAE1/SUN/susim_hr.flx'
      CALL read1(nw,wl,yg1)

C      fil = 'DATAE1/SUN/wmo85.flx'
C      CALL read2(nw,wl,yg1)
      
C      fil = 'DATAE1/SUN/extsol.flx'
C      nhead = 3
C      n =121

C      fil = 'DATAE1/SUN/lowsun3.flx'
C      nhead = 3
C      n = 4327

C      fil = 'DATAE1/SUN/modtran1.flx'
C      nhead = 6
C      n = 14980

C      fil = 'DATAE1/SUN/nicolarv.flx'
C      nhead = 8
C      n = 1260

C      fil = 'DATAE2/SUN/solstice.flx'
C unofficial - do not use
C      nhead = 11
C      n = 2047

C      fil = 'DATAE2/SUN/suntoms.flx'
C unofficial - do not use
C      nhead = 3
C      n = 1200
C* suntoms.flx: original data is in milli-Watts m-2 nm-1
C*         y1(i) = y1(i) / 1000.

      fil = 'DATAE1/SUN/neckel.flx'
      nhead = 11
      n = 496
C neckel.flx:  convert from quanta cm-2 s-1 to watts m-2 nm-1
C         y1(i) = y1(i) * 1.E4 * hc / (x1(i) * 1.E-9)

      write(kout,*) fil
      OPEN(UNIT=kin,FILE=fil,STATUS='old')
      DO i = 1, nhead
         READ(kin,*)
      ENDDO
      DO 12, i = 1, n

C do file-specific read, and apply conversions here

         READ(kin,*) x1(i), y1(i)

C neckel.flx:  convert from quanta cm-2 s-1 to watts m-2 nm-1
         y1(i) = y1(i) * 1.E4 * hc / (x1(i) * 1.E-9)

   12 CONTINUE
      CLOSE (kin)

      CALL addpnt(x1,y1,kdata,n,x1(1)*(1.-deltax),0.)
      CALL addpnt(x1,y1,kdata,n,          0.,0.)
      CALL addpnt(x1,y1,kdata,n,x1(n)*(1.+deltax),0.)
      CALL addpnt(x1,y1,kdata,n,      1.e+38,0.)
      CALL ch_inter2(nw,wl,yg2,n,x1,y1,ierr)
      IF (ierr .NE. 0) THEN
         WRITE(*,*) ierr, fil
         STOP
      ENDIF

C Adjoin susim and neckel

      DO 10,  iw = 1, nw-1
         IF (wl(iw) .GT. 350.) THEN
            f(iw) = yg2(iw)
         ELSE
           f(iw) = yg1(iw)
         ENDIF
   10 CONTINUE
      

C_______________________________________________________________________

      IF (LHOOK) CALL DR_HOOK('RDETFL',1,ZHOOK_HANDLE)
      RETURN
      END
