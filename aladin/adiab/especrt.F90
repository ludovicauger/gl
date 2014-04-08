SUBROUTINE ESPECRT(KDIR,LDINCR,LDBCKGR,PSP7Q,PSP7I,PSP7L, &
     & PGP7Q,PGP7I,PGP7L,PTRAJEC,YDSP)

!**** *ESPECRT* - Computes spectral coeffs of 'TV' (TV defined as RT/Rd) or
!                spectral coeffs of T from TV and Q

!     Purpose.
!     --------
!           COMPUTES SPECTRAL COEFFICIENTS OF 'TV' (i.e., RT/Rd) or T

!**   Interface.
!     ----------
!        *CALL* *ESPECRT(KDIR)

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!       M. Szczech CNRM/GMAP stage (based on SPECRT)
!       Original : 01-03-20

!     Modifications.
!     --------------
!    R. El Khatib : 01-12-06 Cleaning sm variables
!    O.Spaniel    : 03-04-15 cleaning-a same named entity from modules
!    C. Fischer   : 03-03-01 Corrected call to ereespe
!    R. Ajjaji    : 03-05-19 correct OpenMP directives for IBM
!    A. Bogatchev : 03-09-22 Phasing to _CY26_r4, introducing the GFL structure
!    M.Hamrud      01-Oct-2003 CY28 Cleaning
!    Y. Seity     : 04-02-06 new arguments to GPRCP (rain,snow,graupel)
!    A. Bogatchev : 04-10-08 Phasing to CY29
!    A. Bogatchev : 06-02-20 Phasing to CY30R2, revised GPRCP
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMSP    , ONLY : SPT      ,SPQ      ,SPL      ,SPI
USE YOMSPJB  , ONLY : SP7T
USE YOMGEM   , ONLY : YRGEM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDIM   , ONLY : YRDIM
USE YOMMP    , ONLY : YRMP
USE YOMCST   , ONLY : RD
USE YOMGMV5  , ONLY : GMV5,GMV5S, YT5
USE YOMGFL   , ONLY : GFL
USE YOMGFL5  , ONLY : GFL5
USE YOM_YGFL , ONLY : YGFL, YQ, YL, YI,YR, YS, YG
USE TRAJECTORY_MOD,ONLY : LTRAJGP, GET_TRAJ_GRID
USE YOMCT3   , ONLY : NSTEP
USE YOMLUN   , ONLY : NULOUT
USE YOMTRAJ  , ONLY : TRAJ_TYPE, LPRTTRAJ
USE SPECTRAL_FIELDS_DATA, ONLY: SPECTRAL_FIELD


!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KDIR
LOGICAL, OPTIONAL ,INTENT(IN)    :: LDINCR
LOGICAL, OPTIONAL ,INTENT(IN)    :: LDBCKGR
REAL(KIND=JPRB), OPTIONAL, INTENT(IN)  :: PSP7Q(:,:)
REAL(KIND=JPRB), OPTIONAL, INTENT(IN)  :: PSP7I(:,:)
REAL(KIND=JPRB), OPTIONAL, INTENT(IN)  :: PSP7L(:,:)
REAL(KIND=JPRB), OPTIONAL, INTENT(IN)  :: PGP7Q(:,:,:)
REAL(KIND=JPRB), OPTIONAL, INTENT(IN)  :: PGP7I(:,:,:)
REAL(KIND=JPRB), OPTIONAL, INTENT(IN)  :: PGP7L(:,:,:)
TYPE(TRAJ_TYPE), OPTIONAL, INTENT(IN)  :: PTRAJEC
TYPE(spectral_field), OPTIONAL, INTENT(INOUT)  :: YDSP

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZT(YRDIM%NPROMA,YRDIMV%NFLEVG,YRDIM%NGPBLKS)
REAL(KIND=JPRB) :: ZR  (YRDIM%NPROMA,YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZGFL7Q(YRDIM%NPROMA,YRDIMV%NFLEVG,YRDIM%NGPBLKS),ZGFL7I(YRDIM%NPROMA,YRDIMV%NFLEVG,YRDIM%NGPBLKS)
REAL(KIND=JPRB) :: ZGFL7L(YRDIM%NPROMA,YRDIMV%NFLEVG,YRDIM%NGPBLKS)
LOGICAL         :: LLINCR,LLBCKGR

INTEGER(KIND=JPIM) :: IEND, IST, JKGLO, JL, JLEV, IBL
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "einv_trans.h"
#include "edir_trans.h"

#include "gprcp.intfb.h"
#include "abor1.intfb.h"

!     ------------------------------------------------------------------
ASSOCIATE(NFLEVG=>YRDIMV%NFLEVG, NPROMA=>YRDIM%NPROMA, NGPBLKS=>YRDIM%NGPBLKS, &
 & NSPEC2=>YRDIM%NSPEC2, NGPTOT=>YRGEM%NGPTOT, NBSETLEV=>YRMP%NBSETLEV)
IF (LHOOK) CALL DR_HOOK('ESPECRT',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    COMPUTES SPECTRAL COEFFS OF 'TV' OR T
!              -------------------------------------
! if the fields contain increments we use the trajectory q field to
!   calculate the convertion from Tv to T. The GFL field contains
!   the humidity increment, so it cannot be used to do the convertion
IF(PRESENT(LDINCR)) THEN
  LLINCR=LDINCR
ELSE
  LLINCR=.FALSE.
ENDIF
IF(LLINCR.AND.(.NOT. PRESENT(PTRAJEC))) THEN
  CALL ABOR1('MISSING TRAJECTORY OF MOISTURE TO CONVERT Tv->T')
ENDIF
IF(PRESENT(LDBCKGR)) THEN
  LLBCKGR=LDBCKGR
ELSE
  LLBCKGR=.FALSE.
ENDIF
IF (LLINCR) THEN
  IF( LTRAJGP )THEN

    !   Retrieve grid-point trajectory. We only need humidity

    IF (.NOT.ASSOCIATED(GMV5))  ALLOCATE (GMV5(NPROMA,NFLEVG,YT5%NDIM,NGPBLKS))
    IF (.NOT.ASSOCIATED(GMV5S)) ALLOCATE (GMV5S(NPROMA,YT5%NDIMS,NGPBLKS))
    IF (.NOT.ASSOCIATED(GFL5))  ALLOCATE (GFL5(NPROMA,NFLEVG,YGFL%NDIM5,NGPBLKS))
!    CALL GET_TRAJ_GRID(GMV5,GMV5S,GFL5,KSTEP=NSTEP)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JKGLO,IEND,IBL)
    DO JKGLO=1,NGPTOT,NPROMA
      IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
      IBL=(JKGLO-1)/NPROMA+1
      IF(.NOT.ASSOCIATED(PTRAJEC%MAIN(IBL)%GFL))&
         & CALL ABOR1('READING TRAJEC%MAIN: TRAJEC%MAIN%GFL NOT ALLOCATED')  
      GFL5(1:IEND,:,1:YGFL%NDIM5,IBL)=PTRAJEC%MAIN(IBL)%GFL(1:IEND,:,1:YGFL%NDIM5)
    ENDDO
!$OMP END PARALLEL DO
    IF (LPRTTRAJ)  WRITE(NULOUT,*)'GREPTRAJ GET_TRAJ_GRID GRID/GFL in ESPECRT'
  ELSE
    IF(.NOT.ASSOCIATED(GFL5)) CALL ABOR1('ESPECRT:GFL5 NOT ALLOCATED')
    IF(.NOT.ASSOCIATED(GMV5)) CALL ABOR1('ESPECRT:GMV5 NOT ALLOCATED')
  ENDIF
ENDIF
CALL GSTATS(25,0)
IF (.NOT. LLBCKGR) THEN
  IF(PRESENT(YDSP)) THEN
    CALL EINV_TRANS(PSPSCALAR=YDSP%T,KVSETSC=NBSETLEV,KPROMA=NPROMA,PGP=ZT)
  ELSE
    CALL EINV_TRANS(PSPSCALAR=SPT,KVSETSC=NBSETLEV,KPROMA=NPROMA,PGP=ZT)
  ENDIF
  IF (.NOT.LLINCR) THEN
    IF(YQ%LSP) THEN
      IF(PRESENT(YDSP)) THEN
        CALL EINV_TRANS(PSPSCALAR=YDSP%Q,KVSETSC=NBSETLEV,KPROMA=NPROMA, &
         & PGP=GFL(:,:,YQ%MP,:))
      ELSE
        CALL EINV_TRANS(PSPSCALAR=SPQ,KVSETSC=NBSETLEV,KPROMA=NPROMA, &
         & PGP=GFL(:,:,YQ%MP,:))
      ENDIF
    ENDIF
    IF(YL%LSP) THEN
      IF(PRESENT(YDSP)) THEN
        CALL EINV_TRANS(PSPSCALAR=YDSP%L,KVSETSC=NBSETLEV,KPROMA=NPROMA, &
         & PGP=GFL(:,:,YL%MP,:))
      ELSE
        CALL EINV_TRANS(PSPSCALAR=SPL,KVSETSC=NBSETLEV,KPROMA=NPROMA, &
         & PGP=GFL(:,:,YL%MP,:))
      ENDIF
    ENDIF
    IF(YI%LSP) THEN
      IF(PRESENT(YDSP)) THEN
        CALL EINV_TRANS(PSPSCALAR=YDSP%I,KVSETSC=NBSETLEV,KPROMA=NPROMA, &
         & PGP=GFL(:,:,YI%MP,:))
      ELSE
        CALL EINV_TRANS(PSPSCALAR=SPI,KVSETSC=NBSETLEV,KPROMA=NPROMA, &
         & PGP=GFL(:,:,YI%MP,:))
      ENDIF
    ENDIF
   ENDIF

  CALL GSTATS(1038,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) &
!$OMP&PRIVATE(JKGLO,IST,IEND,JLEV,JL,IBL,ZR)
  DO JKGLO=1,NGPTOT,NPROMA
    IST = 1
    IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1
    IF (.NOT.LLINCR) THEN
      CALL GPRCP(NPROMA,IST,IEND,NFLEVG,PGFL=GFL(:,:,:,IBL),PR=ZR)
    ELSE
      CALL GPRCP(NPROMA,IST,IEND,NFLEVG,PQ=GFL5(:,:,YQ%MP5,IBL),PR=ZR)
    ENDIF

    IF (KDIR == 0) THEN
      DO JLEV=1,NFLEVG
        DO JL=IST,IEND
          ZT(JL,JLEV,IBL)=ZR(JL,JLEV)*ZT(JL,JLEV,IBL)/RD
        ENDDO
      ENDDO
    ELSE
      DO JLEV=1,NFLEVG
        DO JL=IST,IEND
          ZT(JL,JLEV,IBL)=RD*ZT(JL,JLEV,IBL)/ZR(JL,JLEV)
        ENDDO
      ENDDO
    ENDIF
  ENDDO
!$OMP END PARALLEL DO
  CALL GSTATS(1038,1)
  IF(PRESENT(YDSP)) THEN
    CALL EDIR_TRANS(PSPSCALAR=YDSP%T,KVSETSC=NBSETLEV,KPROMA=NPROMA,PGP=ZT)
  ELSE
    CALL EDIR_TRANS(PSPSCALAR=SPT,KVSETSC=NBSETLEV,KPROMA=NPROMA,PGP=ZT)
  ENDIF
ELSE
  CALL EINV_TRANS(PSPSCALAR=SP7T,KVSETSC=NBSETLEV,KPROMA=NPROMA,PGP=ZT)
  IF(PRESENT(PSP7Q).AND.UBOUND(PSP7Q,2)==NSPEC2) THEN
    CALL EINV_TRANS(PSPSCALAR=PSP7Q,KVSETSC=NBSETLEV,KPROMA=NPROMA, &
     & PGP=ZGFL7Q)
    write(nulout,*) 'background T-->Tv: Q taken from spectral'
  ELSEIF (PRESENT(PGP7Q).AND.UBOUND(PGP7Q,1)==NPROMA.AND. &
     & UBOUND(PGP7Q,2)==NFLEVG.AND.UBOUND(PGP7Q,3)==NGPBLKS) THEN
    ZGFL7Q(:,:,:)=PGP7Q(:,:,:)
    write(nulout,*) 'background T-->Tv: Q taken from gridpoint'
  ELSE
    ZGFL7Q(:,:,:)=0.0_JPRB
    write(nulout,*) 'background T-->Tv: Q is assumed to be zero'
  ENDIF
  IF(PRESENT(PSP7L).AND.UBOUND(PSP7L,2)==NSPEC2) THEN
    CALL EINV_TRANS(PSPSCALAR=PSP7L,KVSETSC=NBSETLEV,KPROMA=NPROMA, &
     & PGP=ZGFL7L)
    write(nulout,*) 'background T-->Tv: L taken from spectral'
  ELSEIF (PRESENT(PGP7L).AND.UBOUND(PGP7L,1)==NPROMA.AND. &
     & UBOUND(PGP7L,2)==NFLEVG.AND.UBOUND(PGP7L,3)==NGPBLKS) THEN
    ZGFL7L(:,:,:)=PGP7L(:,:,:)
    write(nulout,*) 'background T-->Tv: L taken from gridpoint'
  ELSE
    ZGFL7L(:,:,:)=0.0_JPRB
    write(nulout,*) 'background T-->Tv: L is assumed to be zero'
  ENDIF
  IF(PRESENT(PSP7I).AND.UBOUND(PSP7I,2)==NSPEC2) THEN
    CALL EINV_TRANS(PSPSCALAR=PSP7I,KVSETSC=NBSETLEV,KPROMA=NPROMA, &
     & PGP=ZGFL7I)
    write(nulout,*) 'background T-->Tv: I taken from spectral'
  ELSEIF (PRESENT(PGP7I).AND.UBOUND(PGP7I,1)==NPROMA.AND. &
     & UBOUND(PGP7I,2)==NFLEVG.AND.UBOUND(PGP7I,3)==NGPBLKS) THEN
    ZGFL7I(:,:,:)=PGP7I(:,:,:)
    write(nulout,*) 'background T-->Tv: I taken from gridpoint'
  ELSE
    ZGFL7I(:,:,:)=0.0_JPRB
    write(nulout,*) 'background T-->Tv: I is assumed to be zero'
  ENDIF
  CALL GSTATS(1038,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) &
!$OMP&PRIVATE(JKGLO,IST,IEND,JLEV,JL,IBL,ZR)
  DO JKGLO=1,NGPTOT,NPROMA
    IST =1
    IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1
    CALL GPRCP(NPROMA,IST,IEND,NFLEVG,&
      & PQ=ZGFL7Q(1,1,IBL),PQI=ZGFL7I(1,1,IBL),PQL=ZGFL7L(1,1,IBL),PR=ZR)

    IF (KDIR == 0) THEN
      DO JLEV=1,NFLEVG
        DO JL=IST,IEND
          ZT(JL,JLEV,IBL)=ZR(JL,JLEV)*ZT(JL,JLEV,IBL)/RD
        ENDDO
      ENDDO
    ELSE
      DO JLEV=1,NFLEVG
        DO JL=IST,IEND
          ZT(JL,JLEV,IBL)=RD*ZT(JL,JLEV,IBL)/ZR(JL,JLEV)
        ENDDO
      ENDDO
    ENDIF
  ENDDO
!$OMP END PARALLEL DO
  CALL GSTATS(1038,1)
  CALL EDIR_TRANS(PSPSCALAR=SP7T,KVSETSC=NBSETLEV,KPROMA=NPROMA,PGP=ZT)
ENDIF


CALL GSTATS(25,1)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ESPECRT',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE ESPECRT
