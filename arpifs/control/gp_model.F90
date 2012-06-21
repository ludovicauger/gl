SUBROUTINE GP_MODEL(CDCONF)
!****-------------------------------------------------------------------
!**** *GP_MODEL* - Grid-point model
!****-------------------------------------------------------------------
!     Purpose.   Computations in grid-point space 
!     --------   

!**   Interface.
!     ----------
!        *CALL* *GP_MODEL (..)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------  

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------
!                  CPG     - non-lagged part of grid point computations
!                  CPG2    - non-lagged part of grid point computations (2D)
!                  RADDRV  - radiation driver routine
!                  CPGLAG  - lagged part of grid point computations
!                  CPG2LAG - lagged part of grid point computations (2D)
!                  EC_PHYS - ECMWF Physics

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Deborah Salmond   *ECMWF*

! Modifications
! -------------
!   C. Fischer   01-03-06: Merge LAM version into global code
!   K. YESSAD    01-07-06: Update dummy arguments of CALL_SL.
!   Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!   R. El Khatib 01-08-07: Pruning options
!   D.Salmond (15-10-01) FULLIMP mods
!   J.Vivoda (03-2002) PC schemes for NH dynamics (LPC_XXXX keys) 
!   K. YESSAD (10-2002): option lwrtcfou=T: allow to store a temporal
!    average of transmission coefficients + cleanings.
!   P.Smolikova 02-09-30 : variable d4 in NH (GPPAUX etc.)
!   R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!   Modified 02-10-01 G.Mozdzynski: support for radiation on-demand comms
!   C. Fischer   03-07-16: gppaux -> gmv or zslbuf2aux and zgt1aux -> gmvt1
!   K. YESSAD (04-2003): bug correction for CALL_SL.
!   G. Hello (11-2003): initialization of ZSLBUF to zero.
!   M. Tudor (10-2003): GFLPT
!   01-Oct-2003 M. Hamrud  CY28 Cleaning
!     Modified 04-01-21 C.Temperton: bugfixes for SWE.
!     M.Hortal   01-12-2003  Introduce the possibility of extra-fields coming from the dynamics
!     D.Salmond  02-Apr-2004 Rain Assimilation
!   10-Jun-2004 J. Masek   NH cleaning (LPC_NOTR, LFULLIMP)
!   01-Jul-2004 K. Yessad  Make clearer the tests for PC scheme.
!   29-Jul-2004 R. El Khatib  Security with NRADFR
!   20-Feb-2005 J. Vivoda  3TL Eul PC scheme
!   25-Nov-2004 Y. Seity  Call AROME externalized surface
! End Modifications
!------------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK
USE YOMVAR , ONLY: NUPTRA
USE YOMDIM   , ONLY : NFLEVG   ,&
 & NPROMA   ,&
 & NUNDEFLD ,NGPBLKS  ,NDGENL   ,&
 & NDGLG    ,NDGSAG   ,NDGENG   ,NDGSAL  
USE YOMCT0   , ONLY : NSTOP    ,LSLAG    ,NPROC    ,LRETCFOU ,LWRTCFOU ,&
 & NCONF    ,LELAM    ,LCANARI  ,LPC_FULL ,LTWOTL
USE YOMCT3   , ONLY : NSTEP
USE YOMGEM   , ONLY : RCOLON   ,RSILON   ,RINDX    ,RINDY    ,NLOENG   ,&
 & RATATH   ,RATATX   ,NGPTOT   ,NGPTOT_CAP  
USE YOMDYN   , ONLY : NCURRENT_ITER
USE YOMGC    , ONLY : RCORI    ,GEMU     ,GSQM2    ,GELAM    ,GAW      ,&
 & GECLO    ,GESLO    ,GM       ,GOMVRL   ,GOMVRM   ,&
 & GNORDL   ,GNORDM   ,OROG     ,OROGL    ,OROGM  
USE YOMSC2   , ONLY : NFLDSLB1 ,NFLDSLB2 ,NSLWIDE 
USE YOERAD   , ONLY : NRADFR
USE YOEPHY   , ONLY : LEPHYS   ,LERADI   ,LAGPHY    ,LERAIN
USE YOMMP    , ONLY : NSLCORE  ,NASLB1   ,NSLPROCS ,NSLPAD   ,&
 & NSLMPBUFSZ,NSLRPT  ,NSLSPT   ,NSLSENDPOS,&
 & NSLRECVPOS,NSENDPTR,NRECVPTR ,NSLCOMM   ,&
 & NSLSTA    ,NSLONL  ,NSLOFF   ,NFRSTLOFF ,&
 & MYFRSTACTLAT       ,MYLSTACTLAT  
USE PTRSLB1  , ONLY : RPARSL1   
USE YOMGMV   , ONLY : GMV,GMVS,GMVT1,GMVT1S,YT0,YT9,YT1
USE YOMGFL   , ONLY : GFL,GFLSLP,GFLT1,GFLPT,GFLPC
USE YOMSTOPH , ONLY : RSTOPHU  ,RSTOPHV  ,RSTOPHT  ,RSTOPHQ
USE YOMSEP   , ONLY : NVSEPC, NVSEPL, LFINDVSEP
USE YOMSLPHY , ONLY : LSLPHY
USE YOMLCZ   , ONLY : GPFORCEU ,GPFORCEV ,GPFORCET , GPFORCEQ
USE YOMDPHY  , ONLY : NVEXTRDYN
USE YOMAUX   , ONLY : LVDAUX,NFLDSLB2AUX
USE YOM_YGFL , ONLY : YGFL
USE YOMGMV
USE YOMOML   , ONLY : OML_MAX_THREADS
USE YOMCPG   , ONLY : LCPG_SPLIT
USE YOM_PTR_SSMI , ONLY : LERAIN_ACTIVE
USE YOMPHY   , ONLY : LMPHYS
USE YOMARPHY , ONLY : LARPHY, LGROUND

!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=9)  ,INTENT(IN)    :: CDCONF 

!     ------------------------------------------------------------------


REAL(KIND=JPRB) :: ZEXTRADYN(NPROMA,NFLEVG,NVEXTRDYN,NGPBLKS)

!   --- PHYSICS TENDENCIES TO BE INTERPOLATED AT THE ORIGIN POINT ---
REAL(KIND=JPRB), ALLOCATABLE :: ZPBUP9(:,:,:),ZPBVP9(:,:,:),ZPBTP9(:,:,:),&
 & ZPBGFLP9(:,:,:,:)  
!   --- MISCELLANEOUS ---
REAL(KIND=JPRB), ALLOCATABLE :: ZSLBUF1AUX(:,:), ZSLBUF1(:,:),ZSLBUF2(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSLBUF2AUX(:,:,:)

INTEGER(KIND=JPIM) :: IMAXFLDS,IAUXFLDS,IBL,ICEND,ICENDE,&
 & IOFF,JKGLO,JROF,IGPCOMP,IBLKS

INTEGER(KIND=JPIM) :: IVSEPC(NGPBLKS), IVSEPL(NGPBLKS)
INTEGER(KIND=JPIM) :: IDUMARR(2)

LOGICAL :: LLADNMI,LLINC,LLRETCFOU,LLWRTCFOU0,LL2D

REAL(KIND=JPRB) :: ZZZ
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "call_sl.intfb.h"
#include "cpg.intfb.h"
#include "cpg2.intfb.h"
#include "cpg2lag.intfb.h"
#include "cpglag.intfb.h"
#include "ec_phys.intfb.h"
#include "raddrv.intfb.h"
#include "slcomm.intfb.h"
#include "slextpol.intfb.h"
#include "gp_ssmi.intfb.h"
#include "gp_ssmi_inv.intfb.h"
#include "gp_ptr_ssmi.intfb.h"
#include "surfext.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GP_MODEL',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     ------------------------------------------------------------------
!*       1.    INITIALISATION 
!     ------------------------------------------------------------------

! Total number of grid points - ndglg*ndlon in global / ndguxg*ndlon in LAM
! used for model computations
IF(.NOT.LELAM) THEN
  IGPCOMP=NGPTOT
ELSE
  IGPCOMP=MIN(NGPTOT,NGPTOT_CAP)
ENDIF

IF(NCONF/100 == 2.OR.NCONF/10 == 42.OR.NCONF/10 == 52) THEN
  LL2D = .TRUE.
ELSE
  LL2D = .FALSE.
ENDIF

LLRETCFOU = (.NOT.LAGPHY).AND.(CDCONF(3:3) == 'A'.OR.CDCONF(2:2) == 'E')&
 & .AND.LRETCFOU  
LLWRTCFOU0 = (.NOT.LAGPHY).AND.(CDCONF(3:3) == 'A')&
 & .AND.(CDCONF(4:4) == 'A')&
 & .AND.(NSTEP >= 1 .AND. NSTEP <= NSTOP-1).AND.LWRTCFOU  

IF (CDCONF(3:3) == 'A'.OR.CDCONF(3:3) == 'B'.OR.CDCONF(3:3) == '1') THEN
  IF(YGFL%NUMFLDS>0.AND..NOT.ALLOCATED(GFL)) THEN
    CALL ABOR1('GP_MODEL: GFL NOT ALLOCATED')
  ENDIF
  IF(LPC_FULL.AND.LSLAG.AND.LMPHYS.AND..NOT.ALLOCATED(GFLPT)) THEN
    CALL ABOR1('GP_MODEL: GFLPT NOT ALLOCATED')
  ENDIF
  IF(LPC_FULL.AND..NOT.LTWOTL.AND..NOT.ALLOCATED(GFLPC)) THEN
    CALL ABOR1('GP_MODEL: GFLPC NOT ALLOCATED FOR 3TL PC SCHEME')
  ENDIF  
! Auxiliary fields needed only if d4 in NH
  IF (LVDAUX) THEN
    IF(YAUX%NDIM <= 0) THEN
      CALL ABOR1('GP_MODEL: AUXILIARY FIELD AT T0 NOT ALLOCATED')
    ENDIF
    IF(YT1%MSVDAUX == NUNDEFLD) THEN
      CALL ABOR1('GP_MODEL: AUXILIARY FIELD AT T1 NOT ALLOCATED')
    ENDIF
  ENDIF
ELSE

ENDIF

IF(.NOT.ALLOCATED(GMVT1))  ALLOCATE(GMVT1(NPROMA,NFLEVG,YT1%NDIM,NGPBLKS))
IF(.NOT.ALLOCATED(GMVT1S)) ALLOCATE(GMVT1S(NPROMA,YT1%NDIMS,NGPBLKS))
IF(.NOT.ALLOCATED(GFLT1))  ALLOCATE(GFLT1(NPROMA,NFLEVG,YGFL%NDIM1,NGPBLKS))

IF (LCANARI .AND. LHOOK) CALL DR_HOOK('GP_MODEL',1,ZHOOK_HANDLE)
IF (LCANARI) RETURN

ALLOCATE (ZSLBUF1(NASLB1,NFLDSLB1))
IF (NSLPAD > 0) ZSLBUF1(:,:)=HUGE(ZZZ)
ALLOCATE(ZSLBUF2(NPROMA,NFLDSLB2,NGPBLKS))
ALLOCATE(ZSLBUF2AUX(NPROMA,NFLDSLB2AUX,NGPBLKS))

ZSLBUF2(:,:,:)=0.0_JPRB
ZSLBUF2AUX(:,:,:)=0.0_JPRB

!     ------------------------------------------------------------------
!*       2.    AROME/ALARO EXTERNALIZED SURFACE
!     -----------------------------------------------------------------

IF (LARPHY.AND.LGROUND.AND.(NCURRENT_ITER == 0)) THEN
  IF (NSTEP > 0) THEN
     CALL SURFEXT
  ENDIF
ENDIF

!     ------------------------------------------------------------------
!*       3.    DYNAMICS
!     ------------------------------------------------------------------

IF (.NOT.LL2D) THEN

  IF(LCPG_SPLIT) THEN
    IBLKS=NGPBLKS
  ELSE
    IBLKS=OML_MAX_THREADS()
  ENDIF

  CALL CPG(&
   & CDCONF(4:4),LLRETCFOU,LLWRTCFOU0, &
   & IGPCOMP,IBLKS,LCPG_SPLIT, &
   & GMV,GMVS, &
   & ZSLBUF1,ZSLBUF2,ZSLBUF2AUX,GMVT1,GMVT1S,GFLT1,ZEXTRADYN, &
   & 'CPG')  

ELSE

  IF (.NOT.ALLOCATED(ZSLBUF1AUX)) ALLOCATE(ZSLBUF1AUX(NPROMA,NFLDSLB1))
  DO JKGLO=1,NGPTOT,NPROMA
    ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1
    IOFF=JKGLO

    CALL CPG2(CDCONF(4:4),ICEND,JKGLO,&
     & ZSLBUF1AUX,ZSLBUF2(1,1,IBL),GMV(1,1,1,IBL),GMVS(1,1,IBL),&
     & RCORI(IOFF),GM(IOFF),RATATH(IOFF),RATATX(IOFF),&
     & GOMVRL(IOFF),GOMVRM(IOFF),&
     & OROG(IOFF),OROGL(IOFF) ,OROGM(IOFF),&
     & GMV(1,1,YT0%MU,IBL)  ,GMV(1,1,YT0%MV,IBL),&
     & GMV(1,1,YT0%MUL,IBL) ,GMV(1,1,YT0%MVL,IBL),&
     & GMV(1,1,YT0%MDIV,IBL),GMV(1,1,YT0%MVOR,IBL),&
     & GMVS(1,YT0%MSP,IBL)  ,GMVS(1,YT0%MSPL,IBL),&
     & GMVS(1,YT0%MSPM,IBL),&
     & GMV(1,1,YT9%MU,IBL)  ,GMV(1,1,YT9%MV,IBL),&
     & GMV(1,1,YT9%MDIV,IBL),GMV(1,1,YT9%MSPNL,IBL),&
     & GMVS(1,YT9%MSP,IBL)  ,GMVS(1,YT9%MSPL,IBL),&
     & GMVS(1,YT9%MSPM,IBL),&
     & GMVT1(1,1,YT1%MU,IBL)  ,GMVT1(1,1,YT1%MV,IBL),&
     & GMVT1S(1,YT1%MSP,IBL))  

!          move data from blocked form to latitude (NASLB) form
    IF (LSLAG) THEN
      DO JROF=JKGLO,MIN(JKGLO-1+NPROMA,NGPTOT)
        ZSLBUF1(NSLCORE(JROF),:)=ZSLBUF1AUX(JROF-JKGLO+1,:)
      ENDDO
    ENDIF
  ENDDO
  IF (ALLOCATED(ZSLBUF1AUX)) DEALLOCATE(ZSLBUF1AUX)
ENDIF

LLADNMI = CDCONF(4:4) == 'E' .OR. CDCONF(4:4) == 'F'

!     ------------------------------------------------------------------
!*       4.     ECMWF RADIATION
!     ------------------------------------------------------------------

IF (.NOT.LL2D) THEN
  IF ( LEPHYS .AND. LAGPHY .AND. .NOT.LLADNMI .AND. &
     & LERADI .AND. CDCONF(4:4) /= 'T') THEN
    IF (NRADFR == 0 ) THEN
      CALL ABOR1('GP_MODEL: NRADFR=0 !')
    ELSEIF (MOD(NSTEP,NRADFR) == 0) THEN
      CALL GSTATS(8,2)
      CALL GSTATS(13,0)
      CALL RADDRV(1,NGPTOT,NFLDSLB2,NGPBLKS,&
       & GMV,GMVS,&
       & GELAM(1),GEMU(1),GESLO(1),GECLO(1),ZSLBUF2,GFL)
      CALL GSTATS(13,1)
      CALL GSTATS(8,3)
    ENDIF
  ENDIF
ENDIF

!     ------------------------------------------------------------------
!*       5.     SEMI-LAGRANGIAN INTERPOLATION
!     ------------------------------------------------------------------

IF (LSLAG.AND.LSLPHY) THEN
  ALLOCATE (ZPBUP9(NPROMA,NFLEVG,NGPBLKS))
  ALLOCATE (ZPBVP9(NPROMA,NFLEVG,NGPBLKS))
  ALLOCATE (ZPBTP9(NPROMA,NFLEVG,NGPBLKS))
  ALLOCATE (ZPBGFLP9(NPROMA,NFLEVG,YGFL%NUMFLDS,NGPBLKS))
ENDIF

IF (.NOT.LL2D) THEN

  IVSEPC(:) = 0
  IVSEPL(:) = 0

  IF(LSLAG.AND.((NCURRENT_ITER == 0).OR.(NCURRENT_ITER > 0 .AND. LPC_FULL))) &
   & THEN

!FIELDS: ZSLBUF1 contains PB1 fields to be interpolated (input)
!FIELDS: ZSLBUF2 contains PB2 fields (input and output)
!FIELDS: ZSLBUF2AUX contains PB2 auxiliary fields for d4 (input and output)

    IMAXFLDS=NFLDSLB2
    IAUXFLDS=NFLDSLB2AUX
    CALL CALL_SL(CDCONF(4:4),IMAXFLDS,IAUXFLDS,&
     & IVSEPC,IVSEPL,ZSLBUF1,ZSLBUF2,ZSLBUF2AUX,GFLT1,&
     & ZPBUP9,ZPBVP9,ZPBTP9,ZPBGFLP9,&
     & ZEXTRADYN,&
     & 'CALL_SL')  

    IF(ALLOCATED(ZSLBUF1))DEALLOCATE(ZSLBUF1)

  ENDIF

  CALL GSTATS(8,2)
  CALL GSTATS(10,0)

IF(CDCONF(6:6) == 'V' .AND. LERAIN .AND. NUPTRA == 0)THEN
  LERAIN_ACTIVE=.TRUE.
  CALL GP_PTR_SSMI
  CALL GP_SSMI
ELSE
  LERAIN_ACTIVE=.FALSE.
ENDIF
!     ------------------------------------------------------------------
!*       6.    ECMWF Physics
!     ------------------------------------------------------------------

  IF(LEPHYS .AND. LAGPHY .AND. .NOT. LLADNMI)THEN
    CALL GSTATS(1001,0)
!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JKGLO,ICEND,IBL,IOFF)
    DO JKGLO=1,NGPTOT,NPROMA
      ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
      IBL=(JKGLO-1)/NPROMA+1
      IOFF=JKGLO

      CALL EC_PHYS(CDCONF(4:4),&
       & IBL,ICEND,JKGLO,ICEND,&
       & ZSLBUF2(1,1,IBL),&
       & GMV(1,1,YPH9%MU,IBL),GMV(1,1,YPH9%MV,IBL),&
       & GMV(1,1,YPH9%MT,IBL),GMVS(1,YPH9%MSP,IBL),&
       & GMVT1(1,1,1,IBL),GMVT1S(1,1,IBL),GFLT1(1,1,1,IBL),&
       & GFL(1,1,1,IBL),GFLSLP(1,1,1,IBL),&
       & GEMU(IOFF),&
       & GELAM(IOFF),GESLO(IOFF),GECLO(IOFF),GM(IOFF),&
       & OROG(IOFF),GNORDL(IOFF),GNORDM(IOFF),&
       & GSQM2(IOFF),RCOLON(IOFF),RSILON(IOFF),&
       & RINDX(IOFF),RINDY(IOFF),GAW(IOFF),&
       & RSTOPHU(IOFF),RSTOPHV(IOFF),&
       & RSTOPHT(IOFF),RSTOPHQ(IOFF),&
       & ZPBUP9(1,1,IBL),ZPBVP9(1,1,IBL),&
       & ZPBTP9(1,1,IBL),ZPBGFLP9(1,1,1,IBL),&
       & GPFORCEU(1,1,IBL,0),GPFORCEV(1,1,IBL,0),&
       & GPFORCET(1,1,IBL,0),GPFORCEQ(1,1,IBL,0),&
       & ZEXTRADYN(1,1,1,IBL))  

    ENDDO
!$OMP END PARALLEL DO
    CALL GSTATS(1001,1)
  ENDIF

  IF(LSLAG.AND.LSLPHY)THEN
    DEALLOCATE (ZPBUP9,ZPBVP9,ZPBTP9,ZPBGFLP9)
  ENDIF

IF(CDCONF(6:6) == 'V' .AND. LERAIN .AND. NUPTRA == 0)THEN
  CALL GP_SSMI_INV
ENDIF
!     ------------------------------------------------------------------
!*       7.    TRANSFER TO PUT1 ARRAYS
!     ------------------------------------------------------------------

  CALL GSTATS(1002,0)
!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JKGLO,ICEND,IBL,IOFF,ICENDE)
  DO JKGLO=1,IGPCOMP,NPROMA
    ICEND=MIN(NPROMA,IGPCOMP-JKGLO+1)
    ICENDE=MIN(NPROMA,NGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1
    IOFF=JKGLO

    CALL CPGLAG(NCURRENT_ITER,CDCONF(4:4),&
     & ICEND,JKGLO,ICENDE,&
     & GMV(1,1,1,IBL),GMVS(1,1,IBL),&
     & GM(IOFF),&
     & ZSLBUF2(1,1,IBL),ZSLBUF2AUX(1,1,IBL),GFLT1(1,1,1,IBL),&
     & GMVT1(1,1,1,IBL),&
     & GMVT1S(1,1,IBL),&
     & GFL(1,1,1,IBL),&
     & 'CPGLAG')  

  ENDDO
!$OMP END PARALLEL DO
  CALL GSTATS(1002,1)

  CALL GSTATS(10,1)
  CALL GSTATS(8,3)

  IF (LFINDVSEP) THEN
    DO IBL=1,NGPBLKS
      NVSEPC=MAX(NVSEPC,IVSEPC(IBL))
      NVSEPL=MAX(NVSEPL,IVSEPL(IBL))
    ENDDO
  ENDIF

ELSE

  IF (LSLAG) THEN
    IF (NPROC > 1) THEN
      LLINC = .FALSE.
      CALL SLCOMM(NSLWIDE,NASLB1,NSLPROCS,NSLMPBUFSZ,NSLRPT,&
       & NSLSPT,NSLSENDPOS,NSLRECVPOS,NSENDPTR,NRECVPTR,NSLCOMM,&
       & IDUMARR,IDUMARR,IDUMARR,&
       & NFLDSLB1,LLINC,ZSLBUF1)  
    ENDIF
    CALL SLEXTPOL(NSLWIDE,NSLSTA,NSLONL,NSLOFF,NASLB1,&
     & NDGLG,NDGSAG,NDGENG,NDGSAL,NDGENL,NLOENG,&
     & NFRSTLOFF,MYFRSTACTLAT,MYLSTACTLAT,&
     & IDUMARR,IDUMARR,IDUMARR,&
     & NFLDSLB1,ZSLBUF1,RPARSL1)  
  ENDIF
  DO JKGLO=1,NGPTOT,NPROMA
    ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1
    IOFF=JKGLO
    CALL CPG2LAG(CDCONF(4:4),ICEND,JKGLO,&
     & NASLB1,ZSLBUF1,ZSLBUF2(1,1,IBL),GMV(1,1,1,IBL),GMVS(1,1,IBL),&
     & GM(IOFF),GEMU(IOFF),GSQM2(IOFF),GECLO(IOFF),&
     & GESLO(IOFF),OROG(IOFF),GNORDL(IOFF),&
     & GNORDM(IOFF),RCOLON(IOFF),&
     & RSILON(IOFF),RINDX(IOFF),RINDY(IOFF),&
     & GMVT1(1,1,YT1%MU,IBL)  ,GMVT1(1,1,YT1%MV,IBL),&
     & GMVT1S(1,YT1%MSP,IBL))  
  ENDDO
ENDIF

IF (ALLOCATED(ZSLBUF1)) DEALLOCATE(ZSLBUF1)
IF (ALLOCATED(ZSLBUF2)) DEALLOCATE(ZSLBUF2)
IF (ALLOCATED(ZSLBUF2AUX)) DEALLOCATE(ZSLBUF2AUX)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GP_MODEL',1,ZHOOK_HANDLE)
END SUBROUTINE GP_MODEL
