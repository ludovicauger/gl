SUBROUTINE SUMPFPOS_DEP(YDFPUSERGEO,YDGEOMETRY,LDFPBUF,PLA,PLO,PGM,KNUMD,KNUMPROCFP_DEP)

!**** *SUMPFPOS_DEP*  - SET UP MESSAGE PASSING FOR FULL-POS

!     PURPOSE.
!     --------
!        To initialize control array for the distribution and 
!        to distribute some global fields (DM-distribution linked to
!        departure geometry).

!        Computes the following variables:
!        RFPLA_DEP,RFPLO_DEP,RFPGMS_DEP
!        NFPRGPL_DEP,NFPRGPLX_DEP,NFPNUMD_DEP
!        NUMPROCFP_DEP

!**   INTERFACE.
!     ----------
!       *CALL* *SUMPFPOS_DEP*

!        EXPLICIT ARGUMENTS
!        ------------------
!         INPUT : 
!         LDFPBUF      : .FALSE. if model and fullpos buffer have the same 
!                        characteristics
!         PLA, PLO, PGM: global latitudes, longitudes, map factor
!         KNUMD        : global domain index
!         Output :
!         KNUMPROCFP_DEP : MPI task number for each output point on the interpolation grid

!        IMPLICIT ARGUMENTS
!        ------------------
!        See modules above

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!       SUPROCFP_DEP

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!      RYAD EL KHATIB *METEO-FRANCE* (SUMPFPOS)
!      K. Yessad (rename into SUMPFPOS_DEP)
!      Original : 98-10-05 from sufpg

!     MODIFICATIONS.
!     --------------
!      R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K.Yessad : 27-Feb-2007 Rename into SUMPFPOS_DEP, adapt, clean.
!      K. Yessad (oct 2010): compute RFPGMS_DEP, multi-linear interpolations.
!      R. El Khatib 27-Sep-2013 Differentiation between interpolation grid and
!      output grid
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!-----------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMFPG   , ONLY : RFPLA_DEP,RFPLO_DEP,RFPGMS_DEP, NFPRGPL_DEP,NFPRGPLX_DEP,NFPRGPG_DEP  ,NFPNUMD_DEP
USE YOMFPGIND, ONLY : NFPRGPNUM_DEP,NFPRGPIND_DEP
USE YOMMP0   , ONLY : MYPROC, NPROC
USE YOMFPC   , ONLY : LTRACEFP, LALLOFP, CFPDOM
USE TYPE_FPUSERGEO, ONLY : TFPUSERGEO
USE YOMCST   , ONLY : RPI      ,RA

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE (TFPUSERGEO) ,INTENT(IN)    :: YDFPUSERGEO(:)
TYPE(GEOMETRY)    ,INTENT(IN)    :: YDGEOMETRY
LOGICAL           ,INTENT(IN)    :: LDFPBUF
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLA(NFPRGPG_DEP)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLO(NFPRGPG_DEP)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGM(NFPRGPG_DEP)
INTEGER(KIND=JPIM),INTENT(IN)    :: KNUMD(NFPRGPG_DEP)
INTEGER(KIND=JPIM),INTENT(OUT)   :: KNUMPROCFP_DEP(NFPRGPG_DEP)

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IPL, JJPG, II, IPLP(NPROC), IROC, J, IFPDOM

! ZFPMS: resolution of the output grid, always given in metres
!  (squared average between zonal and meridian resolutions).
REAL(KIND=JPRB) :: ZFPMS(SIZE(YDFPUSERGEO))

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "suprocfp_dep.intfb.h"

!-----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUMPFPOS_DEP',0,ZHOOK_HANDLE)
ASSOCIATE(NLAT=>YDFPUSERGEO%NLAT, RDELX=>YDFPUSERGEO%RDELX, RDELY=>YDFPUSERGEO%RDELY, CFPGRID=>YDFPUSERGEO%CFPGRID)

!-----------------------------------------------------------------------

!*     0. WARNING
!         -------

IFPDOM=SIZE(YDFPUSERGEO)

IF(LTRACEFP) WRITE(NULOUT,'('' SUMPFPOS_DEP PRINTS OUT : '')')

!*     1. COMPUTE CONTROL ARRAY FOR DISTRIBUTION
!         --------------------------------------

!     Number of output point each processor treats :
ALLOCATE(NFPRGPNUM_DEP(NPROC))
IF (LALLOFP) THEN
  WRITE(NULOUT,9990) 'NFPRGPNUM_DEP',SIZE(NFPRGPNUM_DEP),SHAPE(NFPRGPNUM_DEP)
ENDIF

IF (NPROC == 1) THEN

  KNUMPROCFP_DEP(:)=1

  NFPRGPNUM_DEP(:)=NFPRGPG_DEP
  NFPRGPL_DEP=NFPRGPG_DEP
  NFPRGPLX_DEP=NFPRGPG_DEP

ELSE

  CALL SUPROCFP_DEP(YDGEOMETRY,LDFPBUF,PLA,PLO,KNUMPROCFP_DEP)

  NFPRGPNUM_DEP=0
  DO II=1,NFPRGPG_DEP
    NFPRGPNUM_DEP(KNUMPROCFP_DEP(II))=NFPRGPNUM_DEP(KNUMPROCFP_DEP(II))+1
  ENDDO

  NFPRGPL_DEP=NFPRGPNUM_DEP(MYPROC)
  NFPRGPLX_DEP=MAXVAL(NFPRGPNUM_DEP)

ENDIF

!     Global index of each output point in each processor
ALLOCATE(NFPRGPIND_DEP(NFPRGPLX_DEP,NPROC))
IF (LALLOFP) THEN
  WRITE(NULOUT,9990)'NFPRGPIND_DEP',SIZE(NFPRGPIND_DEP),SHAPE(NFPRGPIND_DEP)
ENDIF
IF (NFPRGPLX_DEP > 0) THEN
  NFPRGPIND_DEP(:,:)=-9999999
  IF (NPROC == 1) THEN
    DO JJPG=1,NFPRGPL_DEP
      NFPRGPIND_DEP(JJPG,:)=JJPG
    ENDDO
  ELSE
    IPLP(:)=0
    DO JJPG=1,NFPRGPG_DEP
      IROC=KNUMPROCFP_DEP(JJPG)
      IPLP(IROC)=IPLP(IROC)+1
      NFPRGPIND_DEP(IPLP(IROC),IROC)=JJPG
    ENDDO
  ENDIF
ENDIF

!*     2. DISTRIBUTE FIELDS
!         -----------------

IF (LDFPBUF) THEN
  ALLOCATE(RFPLA_DEP(NFPRGPL_DEP))
  ALLOCATE(RFPLO_DEP(NFPRGPL_DEP))
  ALLOCATE(RFPGMS_DEP(NFPRGPL_DEP))
ENDIF
ALLOCATE(NFPNUMD_DEP(NFPRGPL_DEP))
IF (LALLOFP) THEN
  IF (LDFPBUF) THEN
    WRITE(NULOUT,9990) 'RFPLA_DEP   ',SIZE(RFPLA_DEP),SHAPE(RFPLA_DEP)
    WRITE(NULOUT,9990) 'RFPLO_DEP   ',SIZE(RFPLO_DEP),SHAPE(RFPLO_DEP)
    WRITE(NULOUT,9990) 'RFPGMS_DEP  ',SIZE(RFPGMS_DEP),SHAPE(RFPGMS_DEP)
  ENDIF
  WRITE(NULOUT,9990) 'NFPNUMD_DEP ',SIZE(NFPNUMD_DEP),SHAPE(NFPNUMD_DEP)
ENDIF

!     Compute ZFPMS:
DO J=1, IFPDOM
  IF (CFPGRID(J) == 'GAUSS') THEN
    ! * Arrival grids are Gaussian grids
    ZFPMS(J)=RPI*RA/REAL(NLAT(J),JPRB)
  ELSEIF (CFPGRID(J) == 'LELAM') THEN
    ! * Arrival grid = LELAM grid
    ZFPMS(J)=SQRT(0.5_JPRB*(RDELX(J)*RDELX(J)+RDELY(J)*RDELY(J)))
  ELSE
    ! * Arrival grid = LALON grid
    ZFPMS(J)=(RPI*RA/180._JPRB)*SQRT(0.5_JPRB*(RDELX(J)*RDELX(J)+RDELY(J)*RDELY(J)))
  ENDIF
ENDDO

IF (NFPRGPL_DEP > 0) THEN
  IF (NFPRGPL_DEP == NFPRGPG_DEP) THEN
    ! All points are treated by the same processor           
    IF (LDFPBUF) THEN
      RFPLA_DEP(:)=PLA(:)
      RFPLO_DEP(:)=PLO(:)
    ENDIF
    NFPNUMD_DEP(:)=KNUMD(:)
    IF (LDFPBUF) THEN
      DO JJPG=1,NFPRGPG_DEP
        RFPGMS_DEP(JJPG)=ZFPMS(NFPNUMD_DEP(JJPG))/PGM(JJPG)
      ENDDO
    ENDIF
  ELSE
    ! Actual distribution
    IPL=0
    DO JJPG=1,NFPRGPG_DEP
      IF (KNUMPROCFP_DEP(JJPG) == MYPROC) THEN
        IPL=IPL+1
        IF (LDFPBUF) THEN
          RFPLA_DEP(IPL)=PLA(JJPG)
          RFPLO_DEP(IPL)=PLO(JJPG)
        ENDIF
        NFPNUMD_DEP(IPL)=KNUMD(JJPG)
        IF (LDFPBUF) THEN
          RFPGMS_DEP(IPL)=ZFPMS(NFPNUMD_DEP(IPL))/PGM(IPL)
        ENDIF
      ENDIF
    ENDDO
  ENDIF
ENDIF

!*     3. FINAL PRINTS OUT
!         ----------------

IF (LTRACEFP) THEN
  WRITE(UNIT=NULOUT,FMT='('' NFPRGPL_DEP = '',I6,'' NFPRGPLX_DEP = '',I6)') NFPRGPL_DEP, NFPRGPLX_DEP  
  WRITE(UNIT=NULOUT,FMT='('' ( J CFPDOM        RFPMS)'')')  
  WRITE(UNIT=NULOUT,FMT='('' ('',I2,1X,A10,F10.2'')'')') (J,CFPDOM(J),ZFPMS(J),J=1,IFPDOM)  
ENDIF

! ---------------------------------------------------------------------
9990 FORMAT(1X,'ARRAY ',A13,' ALLOCATED ',8I8)

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUMPFPOS_DEP',1,ZHOOK_HANDLE)
END SUBROUTINE SUMPFPOS_DEP
