SUBROUTINE GP_MODEL_AD(CDCONF)

! GP_MODEL_AD - Model (adjoint)

! Purpose 
! -------
!   Interface to Adjoint grid-point model

! Interface
! ---------
!   CDCONF - configuration of work (see doc.)

! Externals
! ---------
!   See the "include" topic below.

! Method
! ------

! Reference
! ---------
!   ECMWF Research Department documentation of the IFS

! Author
! ------
!   Deborah Salmond (ECMWF)

! Modifications
! -------------
!   06-Mar-2001 C. Fischer     Merge LAM version into global code
!   01-Oct-2002 G. Mozdzynski  support for radiation on-demand comms
!      Mar-2003 J. Vivoda      PC schemes for NH dynamics (LPC_XXXX keys) 
!   01-Oct-2003 M. Hamrud      CY28 Cleaning
!   24-May-2004 C. Fischer     gmv's set to zero from 1 to ngptot whatever 
!                              model (instead of igpcomp)
!   10-Jun-2004 J. Masek       NH cleaning (LPC_NOTR, LFULLIMP)
!   01-Jul-2004 K. Yessad      Make clearer the tests for PC scheme.
!      Jul-2004 K. Yessad      Modularization of CPGAD according to CPG.
!     J.Vivoda     02-03   : PC schemes for NH dynamics (LPC_XXXX keys) 
!     M.Hamrud     01-Oct-2003 CY28 Cleaning
!     C. Temperton 03-12-22: Fix for the case LSFLAG=F, LSPRT=T
!   03-03-2006  R.Brozkova set T1 arrays to zero for security (extension zone problem)
!   05-04-2006  M. Jidane  : CY31 Phasing
!   01-08-2006  D. Salmond : 4D-Var rain assimilation
!   04-Jun-2007 M. Jidane  : Fix NSLCORE bug
!   25-Apr-2008 A. Geer    : Multiple sensor 4D-Var rain assimilation
!   23-Sep-2008 A. Geer    : Allow ADTEST to work with 4D-Var rain assimilation
!   09-Mar-2009 W. Bell    : Add azimuth angle for windsat-like sensors
!   16-Dec-2009 F. Karbou  : Allow surface emissivity handling
!   21-Sep-2010 A. Geer    : Streamline the all-sky code
!   Jan 2011 G. Mozdzynski : OOPS cleaning, use of derived type SL_STRUCT
!   G.Mozdzynski (Feb 2011): OOPS cleaning, use of derived type TGSGEOM
!   G.Mozdzynski (Feb 2011): OOPS cleaning, use of derived types TGSGEOM and TCSGEOM
!   11-Jan-2012 A. Geer    : Remove rain assimilation (MWAVE) - it's in HOP now
!   F. Vana     19-03-2012 : bug fix for LSPRT
!   K. Yessad (Nov 2012): simplify testings.
! End Modifications
!------------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM   , ONLY : NFLEVG, NPROMA, NGPBLKS, NDGSAG, NDGENG, NSMAX
USE YOMCT0   , ONLY : LR2D, LSLAG, LELAM, LSPRT
USE YOMSC2   , ONLY : NFLDSLB2 ,NFLDSLB1 ,NFLDSLB15
USE YOMGEM   , ONLY : YRCSGEOM ,NLOENG,NGPTOT ,NGPTOT_CAP ,YRCSGEOMAD 
USE YOMGC    , ONLY : YRGSGEOM  ,YRGSGEOMAD, YROROG
USE YOMMP    , ONLY : MYFRSTACTLAT ,MYLSTACTLAT ,NFRSTLOFF  
USE YOMSLREP , ONLY : LSLADREP  ,NGPTOTAD  ,NADCORE
USE YOEPHY   , ONLY : LEPHYS   ,LEGBRAD
USE YOPHNC   , ONLY : LETRAJP
USE YOMGMV   , ONLY : GMV, GMVS, GMVT1, GMVT1S, YT1, YT0, YT9
USE YOMGMV5  , ONLY : GMV5, GMV5S, YT5
USE SURFACE_FIELDS_MIX , ONLY : SP_SB, SP_SG, SP_RR, SD_VN, SD_VD
USE YOMGFL   , ONLY : GFL,GFLT1
USE YOMGFL5  , ONLY : GFL5
USE YOM_YGFL , ONLY : YGFL,YGFLC
USE YOMGBRAD , ONLY : LEGBRAD_ACTIVE
USE EINT_MOD , ONLY : YRSL, YRAD, SL_STRUCT

!    -------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=9)  ,INTENT(IN)    :: CDCONF 

!    -------------------------------------------------------------------

TYPE(SL_STRUCT),POINTER :: YLSL
REAL(KIND=JPRB), ALLOCATABLE :: ZSLBUFTEMP(:), ZSLBUF2X(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGMVT1X(:,:,:,:),ZGMVT1SX(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGFLT1X(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSLBUF2(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSLBUF1AUX(:,:), ZSLBUF1(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSLBUF15AUX(:,:), ZSLBUF15(:,:)

INTEGER(KIND=JPIM) :: IBL, ICEND, IGPCOMP, &
 & ILSB, ILFB, JGLLOC, IST, IEND, &
 & JKGLO, JROF, JLEV,&
 & ISLB2,JFLD,IGPTOT,J

REAL(KIND=JPRB), ALLOCATABLE :: ZGBRAD_OBS_BUF(:), ZGBRAD_RR_BUF_AD(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: IGBRAD_BUF(:)

REAL(KIND=JPRB) :: ZZZ
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!    -------------------------------------------------------------------

#include "call_sl_ad.intfb.h"
#include "cpg25.intfb.h"
#include "cpg2ad.intfb.h"
#include "cpg2lagad.intfb.h"
#include "cpg5.intfb.h"
#include "cpg_drv_ad.intfb.h"
#include "cpglagad.intfb.h"
#include "ec_phys_drv_ad.intfb.h"
#include "ladad.intfb.h"
#include "pre_sladrep.intfb.h"
#include "gbrad_get_ad.intfb.h"

!    -------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GP_MODEL_AD',0,ZHOOK_HANDLE)

!    -------------------------------------------------------------------

!    -------------------------------------------------------------------
!*       1.    INITIALISATION
!    -------------------------------------------------------------------

IF( LSLADREP )THEN
  YLSL => YRAD
ELSE
  YLSL => YRSL
ENDIF

! Total number of grid points - ndglg*ndlon in global / ndguxg*ndlon in LAM
! used for model computations

! Changed NGPTOT into IGPCOMP in order to pass properly
! the scan of NSLCORE values for the LAM models
IF(.NOT.LELAM) THEN
  IGPCOMP=NGPTOT
ELSE
  IGPCOMP=MIN(NGPTOT,NGPTOT_CAP)
ENDIF

CALL GSTATS(1222,0)
IF(.NOT.ASSOCIATED(GFLT1)) THEN
  ALLOCATE(GFLT1(NPROMA,NFLEVG,YGFL%NDIM1,NGPBLKS))
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(J)
  DO J=1,NGPBLKS
    GFLT1(:,:,:,J)=0.0_JPRB
  ENDDO
!$OMP END PARALLEL DO
ENDIF
IF (LSLAG) THEN
  IF (.NOT.ALLOCATED(ZSLBUF1)) THEN
    ALLOCATE (ZSLBUF1(YLSL%NASLB1,NFLDSLB1))
    IF (YLSL%NSLPAD > 0) THEN
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(J)
      DO J=1,NFLDSLB1
        ZSLBUF1(:,J)=HUGE(ZZZ)
      ENDDO
!$OMP END PARALLEL DO
      ILSB=MAX(NDGSAG,MYFRSTACTLAT-YLSL%NSLWIDE)-NFRSTLOFF
      ILFB=MIN(NDGENG,MYLSTACTLAT +YLSL%NSLWIDE)-NFRSTLOFF
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JGLLOC,IST,IEND)
      DO JGLLOC=ILSB,ILFB
        IF (NLOENG(JGLLOC+NFRSTLOFF) == YLSL%NSLONL(JGLLOC)) THEN
          IST =YLSL%NSLOFF(JGLLOC)
          IEND=YLSL%NSLOFF(JGLLOC)+YLSL%NSLONL(JGLLOC)+2
        ELSE
          IST =YLSL%NSLOFF(JGLLOC)+1
          IEND=YLSL%NSLOFF(JGLLOC)+YLSL%NSLONL(JGLLOC)
        ENDIF
        ZSLBUF1(IST:IEND,:)=0.0_JPRB
      ENDDO
!$OMP END PARALLEL DO
    ELSE
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(J)
      DO J=1,NFLDSLB1
        ZSLBUF1(:,J)=0.0_JPRB
      ENDDO
!$OMP END PARALLEL DO
    ENDIF
  ENDIF
  ALLOCATE (ZSLBUF15(YLSL%NASLB1,NFLDSLB15))
  IF (YLSL%NSLPAD > 0) THEN
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(J)
    DO J=1,NFLDSLB15
      ZSLBUF15(:,J)=HUGE(ZZZ)
    ENDDO
!$OMP END PARALLEL DO
  ENDIF
ENDIF

IF (.NOT.ALLOCATED(ZSLBUF2)) ALLOCATE (ZSLBUF2(NPROMA,NFLDSLB2,NGPBLKS))
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(J)
DO J=1,NGPBLKS
  ZSLBUF2(:,:,J)=0.0_JPRB
ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1222,1)

IF(LEGBRAD)THEN
  LEGBRAD_ACTIVE=.TRUE.
ELSE
  LEGBRAD_ACTIVE=.FALSE.
ENDIF

ALLOCATE( ZGBRAD_OBS_BUF(NGPTOT) )
ALLOCATE( ZGBRAD_RR_BUF_AD(NGPTOT) )
ALLOCATE( IGBRAD_BUF(NGPTOT) ) 

!    -------------------------------------------------------------------
!*       2.    TRAJECTORY HANDLING.
!    -------------------------------------------------------------------

IF (LSLAG) THEN

  !*   NON-LAGGED PART OF TRAJECTORY COMPUTATIONS:
  !    CPG25/CPG5 will read the saved semi-Lagrangian buffer
  !    information and refill the buffers directly.

  CALL GSTATS(1011,0)
!$OMP PARALLEL PRIVATE(JKGLO,ICEND,IBL,ZSLBUF15AUX,JFLD,JROF)

  ALLOCATE (ZSLBUF15AUX(NPROMA,NFLDSLB15))

!$OMP DO SCHEDULE(DYNAMIC,1)

  DO JKGLO=1,IGPCOMP,NPROMA
    ICEND=MIN(NPROMA,IGPCOMP-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1
    IF (.NOT.LR2D) THEN
      CALL CPG5(ICEND,JKGLO,ZSLBUF15AUX,ZSLBUF2(1,1,IBL))  
    ELSE
      CALL CPG25(CDCONF(4:4),&
       & ICEND,JKGLO,ZSLBUF15AUX,ZSLBUF2(1,1,IBL),&
       & YRGSGEOM(IBL),YROROG(IBL),&
       & GMV5(:,:,YT5%MU,IBL)  ,GMV5(:,:,YT5%MV,IBL),&
       & GMV5(:,:,YT5%MUL,IBL) ,GMV5(:,:,YT5%MVL,IBL),&
       & GMV5(:,:,YT5%MDIV,IBL),GMV5(:,:,YT5%MVOR,IBL),&
       & GMV5S(:,YT5%MSP,IBL) ,GMV5S(:,YT5%MSPL,IBL),&
       & GMV5S(:,YT5%MSPM,IBL))  
    ENDIF
    ! move data from blocked form to latitude (NASLB1) form
    DO JFLD=1,NFLDSLB15
      DO JROF=JKGLO,MIN(JKGLO-1+NPROMA,IGPCOMP)
        ZSLBUF15(YLSL%NSLCORE(JROF),JFLD)=ZSLBUF15AUX(JROF-JKGLO+1,JFLD)
      ENDDO
    ENDDO

  ENDDO

!$OMP END DO
  DEALLOCATE(ZSLBUF15AUX)
!$OMP END PARALLEL
  CALL GSTATS(1011,1)
ELSE
  CALL GSTATS(1222,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(J)
  DO J=1,NGPBLKS
    ZSLBUF2(:,:,J) = 0.0_JPRB
  ENDDO
!$OMP END PARALLEL DO
  CALL GSTATS(1222,1)
  IF (LSPRT) THEN
!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JKGLO,ICEND,IBL)
    DO JKGLO=1,NGPTOT,NPROMA
      ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
      IBL=(JKGLO-1)/NPROMA+1
      CALL CPG5(ICEND,JKGLO,ZSLBUF15AUX,ZSLBUF2(1,1,IBL))  
    ENDDO
!$OMP END PARALLEL DO
  ENDIF
ENDIF ! LSLAG

!    -------------------------------------------------------------------
!*       2.    TRANSFER FROM T+DT ARRAYS TO SL BUFFER
!    -------------------------------------------------------------------

IF(.NOT.LR2D) THEN
  CALL CPGLAGAD(IGPCOMP,ZSLBUF2,YRGSGEOM,&
   & GMV,GMVS,GFL,GMVT1,GMVT1S,GFLT1)
ELSE
  CALL GSTATS(1012,0)
!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JKGLO,ICEND,IBL)
  DO JKGLO=1,IGPCOMP,NPROMA
    ICEND=MIN(NPROMA,IGPCOMP-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1
    CALL CPG2LAGAD(ICEND,YRGSGEOM(IBL),GMV(:,:,:,IBL),GMVS(:,:,IBL),&
     & GMVT1(:,:,YT1%MU,IBL),GMVT1(:,:,YT1%MV,IBL))  
  ENDDO
!$OMP END PARALLEL DO
  CALL GSTATS(1012,1)
ENDIF

IF(LEGBRAD_ACTIVE)THEN
  CALL GBRAD_GET_AD(ZGBRAD_OBS_BUF,ZGBRAD_RR_BUF_AD,IGBRAD_BUF)
ENDIF

!    -------------------------------------------------------------------
!*       3.    ECMWF Physics (adjoint)
!    -------------------------------------------------------------------

IF(LEPHYS .AND. LETRAJP .AND. .NOT. LR2D)THEN

  CALL EC_PHYS_DRV_AD(IGPTOT,NSMAX,&
    & ZSLBUF2,&
    & GMV,GMVS,GFL,GMVT1,GMVT1S,GFLT1,&
    & SP_SB,SP_SG,SP_RR,SD_VN,SD_VD,&
    & ZGBRAD_OBS_BUF,ZGBRAD_RR_BUF_AD,IGBRAD_BUF)  

ENDIF

!    -------------------------------------------------------------------
!*       4.    SEMI_LAGRANGIAN INTERPOLATION
!    -------------------------------------------------------------------

IF (LSLAG) THEN
  IF( LSLADREP )THEN
    IGPTOT=NGPTOTAD
  ELSE
    IGPTOT=NGPTOT
  ENDIF
  ISLB2=(IGPTOT-1)/NPROMA+1

  IF( LSLADREP )THEN
    ALLOCATE(ZSLBUF2X(NPROMA,NFLDSLB2,ISLB2))
    ALLOCATE(ZGMVT1X(NPROMA,NFLEVG,YT1%NDIM,ISLB2))
    ALLOCATE(ZGMVT1SX(NPROMA,YT1%NDIMS,ISLB2))
    ALLOCATE(ZGFLT1X(NPROMA,NFLEVG,YGFL%NDIM1,ISLB2))
    CALL PRE_SLADREP(ISLB2,GFLT1,ZSLBUF2,ZGMVT1X,ZGMVT1SX,ZGFLT1X,ZSLBUF2X)  
  ENDIF

  IF(.NOT.LR2D) THEN

    IF( LSLADREP )THEN
      CALL CALL_SL_AD(YLSL,IGPTOT,ZSLBUF1,ZSLBUF15,ZSLBUF2X,&
       & ZGMVT1X,ZGMVT1SX,ZGFLT1X,ISLB2,&
       & YRGSGEOMAD,YRCSGEOMAD)
    ELSE
      CALL CALL_SL_AD(YLSL,IGPTOT,ZSLBUF1,ZSLBUF15,ZSLBUF2,&
       & GMVT1,GMVT1S,GFLT1,ISLB2,&
       & YRGSGEOM,YRCSGEOM)
    ENDIF
      
  ELSE

    DO JKGLO=1,IGPTOT,NPROMA
      ICEND=MIN(NPROMA,IGPTOT-JKGLO+1)
      IBL=(JKGLO-1)/NPROMA+1
      IF( LSLADREP )THEN
        CALL LADAD(ICEND,YLSL,YRGSGEOMAD(IBL),YRCSGEOMAD(IBL),&
         & ZSLBUF1,ZSLBUF2X(1,1,IBL),&
         & ZGMVT1X(1,1,1,IBL),ZGMVT1SX(1,1,IBL))
      ELSE
        CALL LADAD(ICEND,YLSL,YRGSGEOM(IBL),YRCSGEOM(IBL),&
         & ZSLBUF1,ZSLBUF2(1,1,IBL),GMVT1(:,:,:,IBL),GMVT1S(:,:,IBL))
      ENDIF
    ENDDO

  ENDIF

  DEALLOCATE(ZSLBUF15)

  IF( LSLADREP )THEN

    ! Update core points for ZSLBUF2 from ZSLBUF2X

    CALL GSTATS(1985,0)
!$OMP PARALLEL PRIVATE(JFLD,JKGLO,IBL,JROF,ZSLBUFTEMP)
    ALLOCATE (ZSLBUFTEMP(YLSL%NASLB1))
!$OMP DO SCHEDULE(STATIC)
    DO JFLD=1,NFLDSLB2
      DO JKGLO=1,NGPTOTAD,NPROMA
        IBL=(JKGLO-1)/NPROMA+1
        DO JROF=JKGLO,MIN(JKGLO-1+NPROMA,NGPTOTAD)
          ZSLBUFTEMP(NADCORE(JROF))=ZSLBUF2X(JROF-JKGLO+1,JFLD,IBL)
        ENDDO
      ENDDO
      DO JKGLO=1,NGPTOT,NPROMA
        IBL=(JKGLO-1)/NPROMA+1
        DO JROF=JKGLO,MIN(JKGLO-1+NPROMA,NGPTOT)
          ZSLBUF2(JROF-JKGLO+1,JFLD,IBL)=ZSLBUFTEMP(YLSL%NSLCORE(JROF))
        ENDDO
      ENDDO
    ENDDO
!$OMP END DO
    DEALLOCATE(ZSLBUFTEMP)
!$OMP END PARALLEL

!$OMP PARALLEL PRIVATE(JFLD,JLEV,JKGLO,IBL,JROF,ZSLBUFTEMP)
    ALLOCATE (ZSLBUFTEMP(YLSL%NASLB1))
!$OMP DO SCHEDULE(STATIC)
    DO JFLD=1,YT1%NDIM
      DO JLEV=1,NFLEVG
        DO JKGLO=1,NGPTOTAD,NPROMA
          IBL=(JKGLO-1)/NPROMA+1
          DO JROF=JKGLO,MIN(JKGLO-1+NPROMA,NGPTOTAD)
            ZSLBUFTEMP(NADCORE(JROF))=ZGMVT1X(JROF-JKGLO+1,JLEV,JFLD,IBL)
          ENDDO
        ENDDO
        DO JKGLO=1,NGPTOT,NPROMA
          IBL=(JKGLO-1)/NPROMA+1
          DO JROF=JKGLO,MIN(JKGLO-1+NPROMA,NGPTOT)
            GMVT1(JROF-JKGLO+1,JLEV,JFLD,IBL)=ZSLBUFTEMP(YLSL%NSLCORE(JROF))
          ENDDO
        ENDDO
      ENDDO
    ENDDO
!$OMP END DO
    DEALLOCATE(ZSLBUFTEMP)
!$OMP END PARALLEL

!$OMP PARALLEL PRIVATE(JFLD,JKGLO,IBL,JROF,ZSLBUFTEMP)
    ALLOCATE (ZSLBUFTEMP(YLSL%NASLB1))
!$OMP DO SCHEDULE(STATIC)
    DO JFLD=1,YT1%NDIMS
      DO JKGLO=1,NGPTOTAD,NPROMA
        IBL=(JKGLO-1)/NPROMA+1
        DO JROF=JKGLO,MIN(JKGLO-1+NPROMA,NGPTOTAD)
          ZSLBUFTEMP(NADCORE(JROF))=ZGMVT1SX(JROF-JKGLO+1,JFLD,IBL)
        ENDDO
      ENDDO
      DO JKGLO=1,NGPTOT,NPROMA
        IBL=(JKGLO-1)/NPROMA+1
        DO JROF=JKGLO,MIN(JKGLO-1+NPROMA,NGPTOT)
          GMVT1S(JROF-JKGLO+1,JFLD,IBL)=ZSLBUFTEMP(YLSL%NSLCORE(JROF))
        ENDDO
      ENDDO
    ENDDO
!$OMP END DO
    DEALLOCATE(ZSLBUFTEMP)
!$OMP END PARALLEL

!$OMP PARALLEL PRIVATE(JFLD,JLEV,JKGLO,IBL,JROF,ZSLBUFTEMP)
    ALLOCATE (ZSLBUFTEMP(YLSL%NASLB1))
!$OMP DO SCHEDULE(STATIC)
    DO JFLD=1,YGFL%NDIM1
      DO JLEV=1,NFLEVG
        DO JKGLO=1,NGPTOTAD,NPROMA
          IBL=(JKGLO-1)/NPROMA+1
          DO JROF=JKGLO,MIN(JKGLO-1+NPROMA,NGPTOTAD)
            ZSLBUFTEMP(NADCORE(JROF))=ZGFLT1X(JROF-JKGLO+1,JLEV,JFLD,IBL)
          ENDDO
        ENDDO
        DO JKGLO=1,NGPTOT,NPROMA
          IBL=(JKGLO-1)/NPROMA+1
          DO JROF=JKGLO,MIN(JKGLO-1+NPROMA,NGPTOT)
            GFLT1(JROF-JKGLO+1,JLEV,JFLD,IBL)=ZSLBUFTEMP(YLSL%NSLCORE(JROF))
          ENDDO
        ENDDO
      ENDDO
    ENDDO
!$OMP END DO
    DEALLOCATE(ZSLBUFTEMP)
!$OMP END PARALLEL
    CALL GSTATS(1985,1)

    DEALLOCATE(ZSLBUF2X)
    DEALLOCATE(ZGMVT1X)
    DEALLOCATE(ZGMVT1SX)
    DEALLOCATE(ZGFLT1X)

  ENDIF ! LSLADREP

ENDIF ! LSLAG

!    -------------------------------------------------------------------
!*       5.    DYNAMICS
!    -------------------------------------------------------------------

CALL GSTATS(1016,0)

IF(.NOT.LR2D) THEN

  CALL CPG_DRV_AD(&
   & CDCONF(4:4),IGPCOMP,YRGSGEOM,YRCSGEOM,YROROG,YLSL, &
   & GMV,GMVS,GFL, &
   & ZSLBUF1,ZSLBUF2,GMVT1,GMVT1S,GFLT1, &
   & GMV5,GMV5S,GFL5)

ELSE

!$OMP PARALLEL PRIVATE(JKGLO,ICEND,IBL,&
!$OMP&ZSLBUF1AUX,JROF,JFLD)

  ALLOCATE (ZSLBUF1AUX(NPROMA,NFLDSLB1))

!$OMP DO SCHEDULE(DYNAMIC,1)

  DO JKGLO=1,IGPCOMP,NPROMA
    ICEND=MIN(NPROMA,IGPCOMP-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1

    IF (LSLAG) THEN
      ! Move data from blocked form to latitude (NASLB1) form
      DO JFLD=1,NFLDSLB1
        DO JROF=JKGLO,MIN(JKGLO-1+NPROMA,IGPCOMP)
          ZSLBUF1AUX(JROF-JKGLO+1,JFLD)=ZSLBUF1(YLSL%NSLCORE(JROF),JFLD)
        ENDDO
      ENDDO
    ENDIF

    CALL CPG2AD(CDCONF(4:4),ICEND,&
     & ZSLBUF1AUX,ZSLBUF2(1,1,IBL),GMV(:,:,:,IBL),GMVS(:,:,IBL),&
     & YRGSGEOM(IBL),YRCSGEOM(IBL),YROROG(IBL),&
     & GMV(:,:,YT0%MU,IBL) ,GMV(:,:,YT0%MV,IBL),&
     & GMV(:,:,YT0%MUL,IBL),GMV(:,:,YT0%MVL,IBL),&
     & GMV(:,:,YT0%MDIV,IBL),&
     & GMV(:,:,YT0%MVOR,IBL),GMVS(:,YT0%MSP,IBL),&
     & GMVS(:,YT0%MSPL,IBL),GMVS(:,YT0%MSPM,IBL),&
     & GMV(:,:,YT9%MU,IBL) ,GMV(:,:,YT9%MV,IBL),&
     & GMV(:,:,YT9%MDIV,IBL),&
     & GMVS(:,YT9%MSP,IBL),&
     & GMVS(:,YT9%MSPL,IBL),GMVS(:,YT9%MSPM,IBL),&
     & GMVT1(:,:,YT1%MU,IBL)  ,GMVT1(:,:,YT1%MV,IBL),&
     & GMVT1S(:,YT1%MSP,IBL),&
     & GMV5(:,:,YT5%MU,IBL)  ,GMV5(:,:,YT5%MV,IBL),&
     & GMV5(:,:,YT5%MUL,IBL) ,GMV5(:,:,YT5%MVL,IBL),&
     & GMV5(:,:,YT5%MDIV,IBL),GMV5(:,:,YT5%MVOR,IBL),&
     & GMV5S(:,YT5%MSP,IBL) ,GMV5S(:,YT5%MSPL,IBL),&
     & GMV5S(:,YT5%MSPM,IBL))  
  ENDDO

!$OMP END DO
  DEALLOCATE(ZSLBUF1AUX)
!$OMP END PARALLEL

ENDIF ! LR2D

CALL GSTATS(1016,1)

!    -------------------------------------------------------------------
!*       6.    DEALLOCATIONS
!    -------------------------------------------------------------------

IF (ALLOCATED(ZSLBUF1)) DEALLOCATE(ZSLBUF1)
IF (ALLOCATED(ZSLBUF15)) DEALLOCATE(ZSLBUF15)
IF (ALLOCATED(ZSLBUF2)) DEALLOCATE(ZSLBUF2)

DEALLOCATE( ZGBRAD_OBS_BUF, ZGBRAD_RR_BUF_AD, IGBRAD_BUF ) 

!    -------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('GP_MODEL_AD',1,ZHOOK_HANDLE)
END SUBROUTINE GP_MODEL_AD
