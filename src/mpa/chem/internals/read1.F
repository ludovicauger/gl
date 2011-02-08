!     ######spl
      SUBROUTINE read1(nw,wl,f)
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

C input: (wavelength grid)
      INTEGER nw
      REAL wl(kw)
      INTEGER iw

C output: (extra terrestrial solar flux)
      REAL f(kw)

C local:

      REAL lambda_hi(10000),irrad_hi(10000)
      REAL lambda
      INTEGER ierr
      INTEGER i, j, n
      CHARACTER*40 FIL

C_______________________________________________________________________

C****** SUSIM irradiance 
C_______________________________________________________________________
C VanHoosier, M. E., J.-D. F. Bartoe, G. E. Brueckner, and
C D. K. Prinz, Absolute solar spectral irradiance 120 nm -
C 400 nm (Results from the Solar Ultraviolet Spectral Irradiance
C Monitor - SUSIM- Experiment on board Spacelab 2), 
C Astro. Lett. and Communications, 1988, vol. 27, pp. 163-168.
C     SUSIM SL2 high resolution (0.15nm) Solar Irridance data.
C     Irradiance values are given in milliwatts/m^2/nanomenters
C     and are listed at 0.05nm intervals.  The wavelength given is
C     the center wavelength of the 0.15nm triangular bandpass.
C     Normalized to 1 astronomical unit.
C  DATA for wavelengths > 350 nm are unreliable
C (Van Hoosier, personal communication, 1994).
C_______________________________________________________________________

C* high resolution

      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('READ1',0,ZHOOK_HANDLE)
      fil = 'DATAE1/SUN/susim_hi.flx'
      write(kout,*) fil
      OPEN(UNIT=kin,FILE=fil,STATUS='old')
      DO 11, i = 1, 7
         READ(kin,*)
   11 CONTINUE
      DO 12, i = 1, 559
         READ(kin,*)lambda,(irrad_hi(10*(i-1)+j), j=1, 10)
   12 CONTINUE
      CLOSE (kin)

C compute wavelengths, convert from mW to W

      n = 559*10
      DO 13, i = 1, n
         lambda_hi(i)=120.5 + FLOAT(i-1)*.05
         irrad_hi(i) = irrad_hi(i)  /  1000.
   13 CONTINUE
C_______________________________________________________________________

      CALL addpnt(lambda_hi,irrad_hi,10000,n,
     >            lambda_hi(1)*(1.-deltax),0.)
      CALL addpnt(lambda_hi,irrad_hi,10000,n,                 0.,0.)
      CALL addpnt(lambda_hi,irrad_hi,10000,n,
     >            lambda_hi(n)*(1.+deltax),0.)
      CALL addpnt(lambda_hi,irrad_hi,10000,n,              1.e38,0.)
      CALL ch_inter2(nw,wl,f,n,lambda_hi,irrad_hi,ierr)
      IF (ierr .NE. 0) THEN
         WRITE(*,*) ierr, fil
         STOP
      ENDIF

C_______________________________________________________________________

      IF (LHOOK) CALL DR_HOOK('READ1',1,ZHOOK_HANDLE)
      RETURN
      END
