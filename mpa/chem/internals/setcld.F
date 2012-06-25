!     ######spl
      SUBROUTINE setcld(nz,z,nw,wl,
     $                  lwc, nlevel,
     $                  dtcld,omcld,gcld)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
CXXX      SUBROUTINE setcld(nz,z,nw,wl,dtcld,omcld,gcld)
CKS:11===================================================================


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
CKS:12===================================================================
CXXX      PARAMETER(kdata=51)
      PARAMETER(kdata=151)
CKS:12===================================================================


C input: (grids)
      REAL wl(kw)
      REAL z(kz)
      INTEGER nz
      INTEGER nw
CKS:13===================================================================
C     LWC is the liquid water content (!! kg/m3 !!) on the calling model
C     grid (which has NLEVEL points: Z(1:NLEVEL) = AZ(*)
      REAL lwc(*)
      INTEGER nlevel
CKS:13===================================================================


C Output: 
      REAL dtcld(kz,kw), omcld(kz,kw), gcld(kz,kw)

C local:

C specified data:
      REAL zd(kdata), cd(kdata), omd(kdata), gd(kdata)
      REAL womd(kdata), wgd(kdata)

C other:
      REAL cz(kz)
      REAL omz(kz)
      REAL gz(kz)
      INTEGER i, iw, n

C External functions:
      REAL fsum
      EXTERNAL fsum
C_______________________________________________________________________


C cloud properties are set for each layer (not each level)

C Set as many clouds as want here:
C First choose a cloud grid, zd(n), in km above sea level
C Can allow altitude variation of omega, g:

CKS:14===================================================================
CXXX      n = 4
CXXX      
CXXX      zd(1) = 5.
CXXX      cd(1) = 0.
CXXX      omd(1) = .9999
CXXX      gd(1) = .85
CXXX
CXXX      zd(2) = 7.
CXXX      cd(2) = 0.
CXXX      omd(2) = .5
CXXX      gd(2) = .5
CXXX
CXXX      zd(3) = 9.
CXXX      cd(3) = 0.
CXXX      omd(3) = .9999
CXXX      gd(3) = .85
CXXX
CXXX      zd(4) = 11.
CXXX
          REAL(KIND=JPRB) :: ZHOOK_HANDLE
          IF (LHOOK) CALL DR_HOOK('SETCLD',0,ZHOOK_HANDLE)
          n = nlevel + 1
          if (n .gt. kdata) stop "SETCLD: not enough memory: KDATA"
          zd(1) = 0
          do 110, i = 2, n
            zd(i) = 0.5*( z(i-1) + z(i) )
110       continue
C
C         calculate cloud optical properties
          do 120, i = 1, nlevel
C
C           reference: Fouquart et al., Rev. Geophys., 1990
C           TAU = 3/2 LWC*DZ / (RHOWATER * Reff)
C           RHOWATER = 1E3 kg/m3
C           Reff = (11 w + 4) 1E-6
C           w = LWC * 1E+3 (in g/cm3, since LWC is given in kg/m3)
C
            cd(i)  = 1.5 * ( lwc(i) * 1E3*(zd(i+1) - zd(i)) )
     +             / ( 1E3 * (11.*lwc(i)*1E+3+4.) * 1E-6)
            omd(i) = .9999
            gd(i)  = .85
C           print '(A,I5,99E12.5)', "I,TAU,LWC,REFF(um)"
C    +            , i, cd(i), lwc(i)
C    +            , ((11.*lwc(i)*1E+3+4.))
120       continue
CKS:14===================================================================

C*****************

C compute integrals and averages over grid layers:
C for g and omega, use averages weigthed by optical depth

C     DO 11, i = 1, n    !***** CHANGED!!See header!!*****
      DO 11, i = 1, n-1
         womd(i) = omd(i) * cd(i)
         wgd(i) = gd(i) * cd(i)
   11 CONTINUE
      CALL inter3(nz,z,cz,  n, zd,cd, 0)
      CALL inter3(nz,z,omz, n, zd,womd, 0)
      CALL inter3(nz,z,gz , n, zd,wgd, 0)

      DO 15, i = 1, nz-1
         IF (cz(i) .GT. 0.) THEN
            omz(i) = omz(i)/cz(i)
            gz(i)  = gz(i) /cz(i)
         ELSE
            omz(i) = 1.
            gz(i) = 0.
         ENDIF
   15 CONTINUE

C      WRITE(kout,*) 'Cloud: ', n, 'levels, tot opt. dep. = ', 
C     $     fsum(nz-1,cz)

C assign at all wavelengths
C (can move wavelength loop outside if want to vary with wavelength)

      DO 17, iw = 1, nw-1
         DO 16, i = 1, nz-1
            dtcld(i,iw) = cz(i)
            omcld(i,iw) = omz(i)
            gcld (i,iw) = gz(i)
   16    CONTINUE
   17 CONTINUE
C_______________________________________________________________________

      IF (LHOOK) CALL DR_HOOK('SETCLD',1,ZHOOK_HANDLE)
      RETURN
      END
