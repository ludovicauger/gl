!     ######spl
       SUBROUTINE sto2xs(nz,nw,xso2,nj,sq)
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

C calling parameters

      INTEGER nz, nw
      REAL xso2(kz,kw)
      INTEGER nj
      REAL sq(kj,kz,kw)

C local

      REAL qy
      INTEGER iw, iz
C______________________________________________________________________________

C quantum yield assumed to be unity
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('STO2XS',0,ZHOOK_HANDLE)
      qy = 1.

C assign cross section values at all wavelengths and at all altitudes
      DO iw = 1, nw-1
        DO iz = 1, nz
          sq(nj,iz,iw) = qy * xso2(iz,iw)
        ENDDO
      ENDDO
C______________________________________________________________________________

      IF (LHOOK) CALL DR_HOOK('STO2XS',1,ZHOOK_HANDLE)
      RETURN
      END
