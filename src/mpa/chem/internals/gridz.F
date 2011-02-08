!     ######spl
      SUBROUTINE gridz(nz,z,az,nlevel)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
CXXX      SUBROUTINE gridz(nz,z)
CKS:8==========================================================================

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

CKS:9==========================================================================
C input: altitudes of calling model (CAUTION: AZ is given in meters,
C                                             Z will be in kilometers!!)
      REAL az(*)
      INTEGER nlevel
CKS:9==========================================================================

C output: altitude working grid:

      REAL z(kz)
      INTEGER nz

C local:

      REAL zincr
      INTEGER i
      LOGICAL ok
C_______________________________________________________________________

C set vertical grid of the atmosphere.  All values should be in km.
C User specifies upright grid (surface at lowest km value, increasing
C upwards:
C     -  NZ = total number of user levels
C     -  Z(I) = altitude in km for each level.
C Note "levels" are vertical points
C      "layers" are vertical distances between levels

C set atmospheric level altitudes (in real km), including 
C top-most level.
C non-uniform spacing is possible 

CKS:10=========================================================================
CXXX      nz = 51 
CXXX      z(1) = 0. 
CXXX      zincr = 1.
CXXX      DO 10, i = 2, nz
CXXX         z(i) = z(1) + FLOAT(i-1) * zincr
CXXX    10 CONTINUE
C
C      use model levels for vertical grid where available
       REAL(KIND=JPRB) :: ZHOOK_HANDLE
       IF (LHOOK) CALL DR_HOOK('GRIDZ',0,ZHOOK_HANDLE)
       do 10, i = 1, nlevel
         z(i) = az(i) *1E-3
10     continue
C
       nz = nlevel
C
C      fill up between model top and 50km with 1km grid spacing
20     continue
       if (z(nz) .ge. 50.) goto 30
         nz = nz + 1
         if (nz .gt. kz) stop "GRIDZ: not enough memory, increase kz"
         z(nz) = z(nz-1) + 1.
       goto 20
C
30     continue
C
CKS:10=========================================================================

C write to record:

      WRITE(kout,*)'z-grid:',nz,z(1),z(nz)

C check grid for assorted improprieties:

      CALL gridck(kz,nz,z,ok)

      IF (.NOT. ok) THEN
         WRITE(kout,*)'STOP in GRIDZ:  The z-grid does not make sense'
         STOP
      ENDIF
C_______________________________________________________________________

      IF (LHOOK) CALL DR_HOOK('GRIDZ',1,ZHOOK_HANDLE)
      RETURN
      END
