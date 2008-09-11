#ifdef RS6K
@PROCESS NOCHECK
#endif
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
!   06-Dec-2004 J. Hague  Load Balancing for Rain Assimilation
!   17-Feb-2005 J. Hague  Multiple Helpers for Load balancing
!   15-Feb-2006 R. Zaaboul  Remove call to SURFEXT
!   22-Nov-2005 D.Salmond & M.Hortal   Mods for coarser/finer physics
!   22-Nov-2005 J. Hague   Clean Load balancing
!   03-03-2006  R.Brozkova set T1 arrays to zero for security (extension zone problem)
!   05-04-2006  M. Jidane : CY31 Phasing
!   01-08-2006  D. Salmond : 4D-Var rain assimilation
!   06-Feb-2007 A.Geer   Call 1DVAR rain during final analysis trajectory to get TBs
!   04-Jun-2007 M. Jidane  : Fix NSLCORE bug
!   25-Apr-2008 A. Geer    : Mutilple sensor 4D-Var rain assimilation
!   23-APR-2008 S.Serrar   : A Tracer Mass Fixer is implemented for GEMS/GHG (controlled by LTRCMFIX)
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
! End Modifications
!------------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK
USE YOMVAR , ONLY: NUPTRA, MUPTRA
USE YOMDIM   , ONLY : NFLEVG   ,NPROMA   ,NGPBLKS  ,NDGENL   ,&
 & NDGLG    ,NDGSAG   ,NDGENG   ,NDGSAL  
USE YOMCT0   , ONLY : NSTOP    ,LSLAG    ,NPROC    ,LRETCFOU ,LWRTCFOU ,&
 & NCONF    ,LELAM    ,LCANARI  ,LPC_FULL ,LTWOTL, LSCREEN, LCOUPLO4_ENV
USE YOMCT3   , ONLY : NSTEP
USE YOMGEM   , ONLY : RCOLON   ,RSILON   ,RINDX    ,RINDY    ,NLOENG   ,&
 & RATATH   ,RATATX   ,NGPTOT   ,NGPTOT_CAP  ,NGPTOTMX, VAH   ,VBH
USE YOMDYN   , ONLY : NSITER   ,NCURRENT_ITER
USE YOMGC    , ONLY : RCORI    ,GEMU     ,GSQM2    ,GELAM    ,&
 & GECLO    ,GESLO    ,GM       ,GOMVRL   ,GOMVRM   ,&
 & GNORDL   ,GNORDM   ,OROG     ,OROGL    ,OROGM  
USE YOMSC2   , ONLY : NFLDSLB1 ,NFLDSLB2 ,NSLWIDE 
USE YOERAD   , ONLY : NRADFR
USE YOEPHY   , ONLY : LEPHYS   ,LERADI   ,LAGPHY    ,LERAIN  ,NEPHYS_PCFULL ,&
 & LEMWAVE
USE YOMMP    , ONLY : NSLCORE  ,NASLB1   ,NSLPROCS ,NSLPAD   ,&
 & NSLRPT  ,NSLSPT   ,NSLSENDPOS,&
 & NSLRECVPOS,NSENDPTR,NRECVPTR ,NSLCOMM   ,&
 & NSLSTA    ,NSLONL  ,NSLOFF   ,NFRSTLOFF ,&
 & MYFRSTACTLAT       ,MYLSTACTLAT
USE PTRSLB1  , ONLY : RPARSL1   
USE YOMGMV   , ONLY : GMV,GMVS,GMVT1,GMVT1S,YT0,YT9,YT1,YPH9
USE YOMGFL   , ONLY : GFL,GFLT1,GFLPT,GFLPC
USE YOMSEP   , ONLY : NVSEPC, NVSEPL, LFINDVSEP
USE YOMSLPHY , ONLY : LSLPHY
USE YOMDPHY  , ONLY : NVEXTRDYN
USE YOM_YGFL , ONLY : YGFL, YGHG, LTRCMFIX, NGHG
USE OML_MOD   , ONLY : OML_MAX_THREADS  
USE YOMCPG   , ONLY : LCPG_SPLIT
USE YOM_PTR_SSMI , ONLY : LERAIN_ACTIVE, M_TB_OB
USE YOMMWAVE , ONLY : LEMWAVE_ACTIVE, N_SATSENS, NMWAVE_DIAG
USE PARMWAVE , ONLY : NMAX_CHAN
USE YOMPHY   , ONLY : LMPHYS
USE YOM_SSMI , ONLY : RAIN_2DCHAN_GP
USE YOMONEDVAR , ONLY : LERAIN_LB, STREAM1D_NUM, STREAM1D_MODE, &
  & STREAM1D_ACTIVE
USE MPL_MODULE , ONLY : MPL_BARRIER, MPL_ALLGATHERV, MPL_BROADCAST
USE YOMDYNCORE, ONLY : LAQUA, LHELDSUAREZ
USE YOMTVRAD , ONLY : MNSERIES 

!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=9)  ,INTENT(IN)    :: CDCONF 

!     ------------------------------------------------------------------


REAL(KIND=JPRB) :: ZEXTRADYN(NPROMA,NFLEVG,NVEXTRDYN,NGPBLKS)

!   --- PHYSICS TENDENCIES TO BE INTERPOLATED AT THE ORIGIN POINT ---
REAL(KIND=JPRB), ALLOCATABLE :: ZPBUP9(:,:,:),ZPBVP9(:,:,:),ZPBTP9(:,:,:),&
 & ZPBGFLP9(:,:,:,:)  
!   --- MISCELLANEOUS ---
REAL(KIND=JPRB), ALLOCATABLE :: ZSLBUF1AUX(:,:),ZSLBUF1(:,:),ZSLBUF2(:,:,:)

INTEGER(KIND=JPIM) :: IMAXFLDS,IBL,ICEND,ICENDE,&
 & IOFF,JKGLO,JROF,IGPCOMP,IBLKS

INTEGER(KIND=JPIM) :: IVSEPC(NGPBLKS), IVSEPL(NGPBLKS)
INTEGER(KIND=JPIM) :: IDUMARR(2)

LOGICAL :: LLADNMI,LLINC,LLRETCFOU,LLWRTCFOU0,LL2D
LOGICAL :: LL_CALLRADDRV

REAL(KIND=JPRB) :: ZZZ
REAL(KIND=JPRB) :: TIMEF,ZT0,ZT1,ZT2

INTEGER(KIND=JPIM) :: IST, IEND, JLEV , JGFL, ISTGLO, ITYPE
REAL(KIND=JPRB) :: ZPRE9(NPROMA,0:NFLEVG),ZPRE1(NPROMA,0:NFLEVG)

REAL(KIND=JPRB) :: ZSPT1(NPROMA),ZSPT9(NPROMA)

REAL(KIND=JPRB) :: ZFIELD3DT1(NPROMA,NFLEVG),ZFIELD3DT0(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZFIELD2DT1(NPROMA,0:NFLEVG),ZFIELD2DT0(NPROMA,0:NFLEVG)
REAL(KIND=JPRB) :: ZFIELD1D(NGPTOTMX,2*NGHG) ,ZNORMS(3,2*NGHG) 


!------ Timing and Printout Variables ----------------
CHARACTER(LEN=1) :: CLCONF 
INTEGER(KIND=JPIM) :: ICNTA(NPROC)
INTEGER(KIND=JPIM) :: J,ICNT,ITIME,IFIRST=0,JSTREAM1D

REAL(KIND=JPRB), ALLOCATABLE :: ZMWAVE_OBS_BUF(:,:,:), &
  & ZMWAVE_TB_BUF(:,:,:), ZMWAVE_OERR_BUF(:,:,:), ZMWAVE_BIAS_BUF(:,:,:), &
  & ZMWAVE_DIAG_BUF(:,:,:), ZMWAVE_GNORM_BUF(:,:), ZMWAVE_ZEN_BUF(:,:)
INTEGER(KIND=JPIM), ALLOCATABLE :: IMWAVE_BUF(:,:)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "call_sl.intfb.h"
#include "cpg.intfb.h"
#include "cpg2.intfb.h"
#include "cpg2lag.intfb.h"
#include "cpglag.intfb.h"
#include "define_pointers_mp9.intfb.h"
#include "gp_ssmi.intfb.h"
#include "gp_ssmi_inv.intfb.h"
#include "gp_ptr_ssmi.intfb.h"
#include "mwave_get.intfb.h"
#include "mwave_put.intfb.h"
#include "mwave_get_tl.intfb.h"
#include "onedvar_raintb_hlp.intfb.h"
#include "ec_phys_drv.intfb.h"
! #include "surfext.intfb.h"
#include "raddrv.intfb.h"
#include "slcomm.intfb.h"
#include "slextpol.intfb.h"
#include "onedvar_raintb_prc.intfb.h"
#include "couplo4_exchange.intfb.h"

#include "gpnorm1.intfb.h"
#include "gppwc.intfb.h"
#include "gppreh.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GP_MODEL',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     ------------------------------------------------------------------
!*       1.    INITIALISATION 
!     ------------------------------------------------------------------

! Total number of grid points - ndglg*ndlon in global / ndguxg*ndlon in LAM
! used for model computations

! Changed NGPTOT into IGPCOMP in order to pass properly
! the scan of NSLCORE values for the LAM models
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
  IF(LPC_FULL.AND.LSLAG.AND.(LEPHYS.OR.LMPHYS).AND..NOT.ALLOCATED(GFLPT)) THEN
    CALL ABOR1('GP_MODEL: GFLPT NOT ALLOCATED')
  ENDIF
  IF(LPC_FULL.AND..NOT.LTWOTL.AND..NOT.ALLOCATED(GFLPC)) THEN
    CALL ABOR1('GP_MODEL: GFLPC NOT ALLOCATED FOR 3TL PC SCHEME')
  ENDIF  
ELSE

ENDIF


IF(.NOT.ALLOCATED(GMVT1))  THEN
  ALLOCATE(GMVT1(NPROMA,NFLEVG,YT1%NDIM,NGPBLKS))
  GMVT1(:,:,:,:)=0.0_JPRB
ENDIF
IF(.NOT.ALLOCATED(GMVT1S)) THEN
  ALLOCATE(GMVT1S(NPROMA,YT1%NDIMS,NGPBLKS))
  GMVT1S(:,:,:)=0.0_JPRB
ENDIF
IF(.NOT.ALLOCATED(GFLT1))  THEN
  ALLOCATE(GFLT1(NPROMA,NFLEVG,YGFL%NDIM1,NGPBLKS))
  GFLT1(:,:,:,:)=0.0_JPRB
ENDIF

IF (LCANARI .AND. LHOOK) CALL DR_HOOK('GP_MODEL',1,ZHOOK_HANDLE)
IF (LCANARI) RETURN

ALLOCATE (ZSLBUF1(NASLB1,NFLDSLB1))
IF (NSLPAD > 0) ZSLBUF1(:,:)=HUGE(ZZZ)
ALLOCATE(ZSLBUF2(NPROMA,NFLDSLB2,NGPBLKS))

!$OMP PARALLEL
!$OMP DO PRIVATE(IBL)
DO IBL=1,NGPBLKS
  ZSLBUF2(:,:,IBL)=0.0_JPRB
ENDDO
!$OMP END DO NOWAIT
!$OMP END PARALLEL

IF(CDCONF(6:6) == 'V' .AND. MNSERIES > 0 .AND. LEMWAVE)THEN
  LEMWAVE_ACTIVE=.TRUE.
ELSE
  LEMWAVE_ACTIVE=.FALSE.
ENDIF
ALLOCATE( ZMWAVE_OBS_BUF(NGPTOT,NMAX_CHAN,N_SATSENS) )
ALLOCATE( ZMWAVE_TB_BUF(NGPTOT,NMAX_CHAN,N_SATSENS) )
ALLOCATE( ZMWAVE_OERR_BUF(NGPTOT,NMAX_CHAN,N_SATSENS) )
ALLOCATE( ZMWAVE_BIAS_BUF(NGPTOT,NMAX_CHAN,N_SATSENS) )
ALLOCATE( ZMWAVE_DIAG_BUF(NGPTOT,NMWAVE_DIAG,N_SATSENS) )
ALLOCATE( ZMWAVE_GNORM_BUF(NGPTOT,N_SATSENS) )
ALLOCATE( ZMWAVE_ZEN_BUF(NGPTOT,N_SATSENS) )
ALLOCATE( IMWAVE_BUF(NGPTOT,N_SATSENS) )

!     ------------------------------------------------------------------
!*       2.    AROME/ALARO EXTERNALIZED SURFACE
!     -----------------------------------------------------------------

! THIS HAS BEEN MOVED UNDER APL_AROME IN THE NPROMA LOOP

IF(LPC_FULL.AND.LTWOTL.AND.LEPHYS)THEN
  CALL DEFINE_POINTERS_MP9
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
   & ZSLBUF1,ZSLBUF2,GMVT1,GMVT1S,GFLT1,ZEXTRADYN, &
   & 'CPG')  

ELSE
!$OMP parallel private(ICEND,IBL,IOFF,ZSLBUF1AUX)
  IF (.NOT.ALLOCATED(ZSLBUF1AUX)) ALLOCATE(ZSLBUF1AUX(NPROMA,NFLDSLB1))
!$OMP do schedule(static,1)
  DO JKGLO=1,IGPCOMP,NPROMA
    ICEND=MIN(NPROMA,IGPCOMP-JKGLO+1)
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
      DO JROF=JKGLO,MIN(JKGLO-1+NPROMA,IGPCOMP)
        ZSLBUF1(NSLCORE(JROF),:)=ZSLBUF1AUX(JROF-JKGLO+1,:)
      ENDDO
    ENDIF
  ENDDO
!$OMP end do
  IF (ALLOCATED(ZSLBUF1AUX)) DEALLOCATE(ZSLBUF1AUX)
!$OMP end parallel
ENDIF

LLADNMI = CDCONF(4:4) == 'E' .OR. CDCONF(4:4) == 'F'

!     ------------------------------------------------------------------
!*       4.     ECMWF RADIATION
!     ------------------------------------------------------------------

IF (.NOT.LL2D) THEN
  IF ( (LEPHYS.OR.LAQUA) .AND. LAGPHY .AND. .NOT.LLADNMI .AND. &
     & LERADI .AND. CDCONF(4:4) /= 'T') THEN
    IF (NRADFR == 0 ) THEN
      CALL ABOR1('GP_MODEL: NRADFR=0 !')
    ELSEIF (MOD(NSTEP,NRADFR) == 0) THEN
      IF (LPC_FULL) THEN
        IF (NEPHYS_PCFULL == 3) &
         & LL_CALLRADDRV=(NCURRENT_ITER == NSITER)
        IF (NEPHYS_PCFULL == 2) LL_CALLRADDRV=(NCURRENT_ITER == 0)
      ELSE
        LL_CALLRADDRV=.TRUE.
      ENDIF
      IF (LL_CALLRADDRV) THEN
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

    IMAXFLDS=NFLDSLB2
    CALL CALL_SL(CDCONF(4:4),IMAXFLDS,&
     & IVSEPC,IVSEPL,ZSLBUF1,ZSLBUF2,GFLT1,&
     & ZPBUP9,ZPBVP9,ZPBTP9,ZPBGFLP9,&
     & ZEXTRADYN,&
     & 'CALL_SL')  

    IF(ALLOCATED(ZSLBUF1))DEALLOCATE(ZSLBUF1)

  ENDIF

  CALL GSTATS(8,2)
  CALL GSTATS(10,0)

!     ------------------------------------------------------------------
!*     TRACER MASS FIXER - MADE OPTIONAL THROUGH LTRCMFIX
!      A FIX FOR A LOSS OR GAIN OF MASS DUE TO THE ADVECTION SCHEME ONLY
!     ------------------------------------------------------------------

  IF(LTRCMFIX) THEN
    DO JGFL=1,NGHG
      DO JKGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
        IBL=(JKGLO-1)/NPROMA+1
        IOFF=JKGLO

! FIELD3DT0 AND FIELD3DT1 ARE RESP. THE FIELDS BEFORE AND AFTER ADVECTION

        DO JLEV=1,NFLEVG
          DO JROF=1,NPROMA
            ZFIELD3DT1(JROF,JLEV)=GFLT1(JROF,JLEV,YGHG(JGFL)%MP1,IBL)
            ZFIELD3DT0(JROF,JLEV)=GFL(JROF,JLEV,YGHG(JGFL)%MP,IBL)
          ENDDO
        ENDDO

        IST=1
        IEND=ICEND

        DO JROF=IST,IEND
          ZSPT9(JROF)=GMVS(JROF,YPH9%MSP,IBL)
          ZPRE9 (JROF,NFLEVG) = EXP(ZSPT9(JROF))
          ZSPT1(JROF)=GMVT1S(JROF,YT1%MSP,IBL)
          ZPRE1 (JROF,NFLEVG) = EXP(ZSPT1(JROF))
        ENDDO

        CALL GPPREH(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZPRE9)
        CALL GPPREH(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZPRE1)


        CALL GPPWC(NPROMA,IST,IEND,NFLEVG,ZFIELD2DT0,ZFIELD3DT0,ZPRE9)
        CALL GPPWC(NPROMA,IST,IEND,NFLEVG,ZFIELD2DT1,ZFIELD3DT1,ZPRE1)


        DO JROF=IST,IEND
          ZFIELD1D(IOFF+JROF-1,2*JGFL-1)=ZFIELD2DT0(JROF,NFLEVG)
          ZFIELD1D(IOFF+JROF-1,2*JGFL)=ZFIELD2DT1(JROF,NFLEVG)
        ENDDO
      ENDDO
    ENDDO

    ISTGLO=1
    ITYPE=1

    CALL GPNORM1(ZFIELD1D,NGPTOTMX,2*NGHG,ISTGLO,ITYPE,.FALSE.,PNORMS=ZNORMS)

    CALL MPL_BROADCAST (PBUF=ZNORMS,KTAG=99,KROOT=1,CDSTRING='GP_MODEL:')

    DO JGFL=1,NGHG
      GFLT1(:,:,YGHG(JGFL)%MP1,:)=GFLT1(:,:,YGHG(JGFL)%MP1,:) * &
       & ZNORMS(1,2*JGFL-1)/ZNORMS(1,2*JGFL)
    ENDDO

  ENDIF

!* END PART FOR TRACER MASS FIXER


IF(LEMWAVE_ACTIVE) THEN
  IF(LSCREEN)THEN
    CALL MWAVE_GET(ZMWAVE_OBS_BUF,IMWAVE_BUF,ZMWAVE_ZEN_BUF)
  ELSE
    CALL MWAVE_GET_TL(IMWAVE_BUF,ZMWAVE_ZEN_BUF)
  ENDIF
ENDIF

IF(CDCONF(6:6) == 'V' .AND. LERAIN .AND. MNSERIES > 0 .AND. &
     &   (NUPTRA == 0 .OR. NUPTRA == MUPTRA) ) THEN

  LERAIN_ACTIVE=.TRUE.

  ! Prevent load balancing on final trajectory (no 
  ! time-consuming 1D-Var retrievals are made.)
  IF (NUPTRA == MUPTRA) LERAIN_LB=.FALSE. 

  CALL GP_PTR_SSMI
  CALL GP_SSMI

  ! Count number of active observations
  ICNT=0
  DO J=1,NGPTOT
    DO JSTREAM1D=1,STREAM1D_NUM
      IF (STREAM1D_MODE(JSTREAM1D) == STREAM1D_ACTIVE ) THEN
        IF(RAIN_2DCHAN_GP(J,JSTREAM1D,1,M_TB_OB) /= 0.0_JPRB) THEN
          ICNT=ICNT+1
        ENDIF
      ENDIF
    ENDDO
  ENDDO
  IFIRST=IFIRST+1
  CALL GSTATS(704,0)
  CALL MPL_BARRIER(CDSTRING='GP_MODEL:')
  CALL GSTATS(704,1)

  CALL MPL_ALLGATHERV(ICNT,ICNTA,CDSTRING='GP_MODEL:')
  ZT0=TIMEF()

  !--- Load Balancing
  IF(LERAIN_LB) CALL ONEDVAR_RAINTB_PRC(ICNTA)
                ! Set up helper processors
ELSE
  LERAIN_ACTIVE=.FALSE.
ENDIF
!     ------------------------------------------------------------------
!*       6.    ECMWF Physics
!     ------------------------------------------------------------------
  IF (LCOUPLO4_ENV) THEN
!   call of oasis4 exchange (put and get) in one go
     CALL COUPLO4_EXCHANGE
  ENDIF

  IF(((LEPHYS.OR.LAQUA.OR.LHELDSUAREZ) .AND. LAGPHY .AND. .NOT. LLADNMI)) THEN
    CLCONF=CDCONF(4:4)
    IF(CDCONF(4:4)=='S')CLCONF='A'
    CALL EC_PHYS_DRV(CLCONF,ZSLBUF2,ZPBUP9,ZPBVP9,ZPBTP9,ZPBGFLP9, &
      &   LERAIN_LB, &
      &   ZMWAVE_OBS_BUF,ZMWAVE_ZEN_BUF,ZMWAVE_TB_BUF,ZMWAVE_OERR_BUF,&
      &   ZMWAVE_BIAS_BUF,ZMWAVE_DIAG_BUF,ZMWAVE_GNORM_BUF,&
      &   IMWAVE_BUF)
  ENDIF

  IF(LERAIN_ACTIVE) THEN
    ZT1=TIMEF()

    !------ Load Balancing Start --------------------
    IF(LERAIN_LB)CALL ONEDVAR_RAINTB_HLP()
      !--- MASTER: Send Done Signal 
      !--- HELPER: Send Ready To Help Signal
      !--- HELPER: Get and Do Work until Done 
    !------ Load Balancing End ----------------------

    ZT2=TIMEF()

    ITIME=INT(ZT2-ZT0)
    CALL GSTATS(705,0)
    CALL MPL_BARRIER(CDSTRING='GP_MODEL:')
    CALL GSTATS(705,1)
!   CALL MPL_ALLGATHERV(ITIME,ITIMEA,CDSTRING='GP_MODEL:')
!   IF(MYPROC == 1) THEN
!     WRITE(NULOUT,'(A,I6)') "TIME FOR PHYSICS WITH RAIN_ACTIVE=T", IFIRST
!     DO J=1,NPROC,16
!       JMAX=MIN(J+16-1,NPROC)
!       WRITE(NULOUT,'(A,16I6)') " PROC= ",(I,I=J,JMAX)
!       WRITE(NULOUT,'(A,16I6)') " OBS = ",(ICNTA(I),I=J,JMAX)
!       WRITE(NULOUT,'(A,16I6)') " MSEC= ",(ITIMEA(I),I=J,JMAX)
!     ENDDO
!   ENDIF
  ENDIF ! Rain Active

  IF(LSLAG.AND.LSLPHY)THEN
    DEALLOCATE (ZPBUP9,ZPBVP9,ZPBTP9,ZPBGFLP9)
  ENDIF

IF(LEMWAVE_ACTIVE)THEN
  CALL MWAVE_PUT(ZMWAVE_TB_BUF,ZMWAVE_OERR_BUF,ZMWAVE_BIAS_BUF,&
    & ZMWAVE_DIAG_BUF,ZMWAVE_GNORM_BUF,IMWAVE_BUF)
ENDIF

IF(LERAIN_ACTIVE)THEN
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
     & GM(IOFF),OROG(IOFF),OROGL(IOFF),OROGM(IOFF),&
     & ZSLBUF2(1,1,IBL),GFLT1(1,1,1,IBL),&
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
      CALL SLCOMM(NSLWIDE,NASLB1,NSLPROCS,NSLRPT,&
       & NSLSPT,NSLSENDPOS,NSLRECVPOS,NSENDPTR,NRECVPTR,NSLCOMM,&
       & IDUMARR,IDUMARR,IDUMARR,&
       & NFLDSLB1,LLINC,ZSLBUF1)  
    ENDIF
    CALL SLEXTPOL(NSLWIDE,NSLWIDE,NSLSTA,NSLONL,NSLOFF,NASLB1,&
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

DEALLOCATE( ZMWAVE_OBS_BUF, ZMWAVE_TB_BUF, ZMWAVE_OERR_BUF, &
  & ZMWAVE_BIAS_BUF, ZMWAVE_DIAG_BUF, ZMWAVE_GNORM_BUF, &
  & ZMWAVE_ZEN_BUF, IMWAVE_BUF  )

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GP_MODEL',1,ZHOOK_HANDLE)
END SUBROUTINE GP_MODEL
