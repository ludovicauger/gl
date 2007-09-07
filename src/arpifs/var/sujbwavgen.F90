SUBROUTINE SUJBWAVGEN

!      SUJBWAVGEN - Generate Covariance matrices for wavelet Jb

!     Purpose: Generate statistics for wavelet Jb
!     -------

!     Interface: called from SUJBWAVELET
!     ---------

!     Author: Mike Fisher 98-06-23
!     ------

!     Modifications:
!     -------------
!       M.Hamrud  : 2000-02-02  Removal of MYSENDA etc.
!       M.Fisher  : 2000-08-22  Removal of call to SUJBCOSU. (It spoils
!                               the vertical matrices for large scales.)
!       D.Dent    : 2000-09-01  Convert from MPE to MPL
!       M.Fisher  : 2000-10-26  Distributed the matrices over PEs
!       M.Fisher  : 2001-12-03  Omega-equation balance operator
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!       E.Holm    : 2004-05-24  Add ozone change of variable 
!       K.Yessad  : Nov 2006  Check that the matrix entering EIGENMD is positive
!        definite.
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN,     ONLY : NULOUT   ,NULERR
USE YOMLAP,     ONLY : NASM0    ,NSPINDXG
USE YOMDIM,     ONLY : NFLEVL   ,NSMAX    ,NSPEC2, NFLSUR, &
 & NSPEC2G  ,NFLEVG   ,NPROMA  , NUMP
USE YOMGEM,     ONLY : NGPTOT
USE YOMSPJB,    ONLY : SPJB    , SP7A3, SP7A2
USE YOMJG,      ONLY : BFACT1   ,BFACT2   ,FGSCNM3D  ,FGSCNM2D, FCEIMN ,&
 &NOFCEF   ,FCEMN3D, FCEMN2D, L_JBVCOORD  ,LJB_OMEGA_BALANCE, &
 & LJB_NONLINEAR_BALANCE, LJB_NONLINEAR_CVHUM, SPJB_VARS_INFO, &
 & N_SPJB_VARS, LJB_UNIVARIATE
USE YOMCVA,     ONLY : NVA3D    ,NVA2D    ,NVATOVV
USE YOMCT0,     ONLY : NPROC    
USE YOMMPI   , ONLY : MREALT
USE YOMVAR   , ONLY : LTOVSCV
USE YOMFCEB  , ONLY : FCEBUF   ,BLTOP  
USE YOMWAVELET, ONLY : LJBWFDMEM, CINBGSTATES  ,N_BGMEMBERS, N_BGDATES, &
 & N_WAVELET_SCALES, WAVELET_FILTERS, GRID_DEFINITION, WAVELET_VCORS, &
 & WAVELET_VCOR_STRUCT  
USE MPL_MODULE, ONLY : MPL_SEND, MPL_RECV, MPL_BARRIER
USE YOMMP,      ONLY : NBSETLEV, NPSP
USE YOMJBCHVAR , ONLY : RQT, RHMIN, RHSTD, O3MIN, O3STD
USE YOMTVRAD , ONLY : NVATOVLENG
USE YOMGRB, ONLY: NGRBVO, NGRBD, NGRBT, NGRBQ, NGRBO3, NGRBLNSP
USE SPECTRAL_FIELDS

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) ::      j, jlev, inm, jn, jm, jscale, ifl, &
 & ipct, jkglo, istc, iendc, jdate, jmember, infcdiffs, it, iq, isp, &
 & imaxflds, ingpblks, ioff, ibl, icend, igptot, inavg, irh, &
 & ifcebo3, jrof, JFIELD, IPTJB, IPTFCE, ILEN, IPTJBQ
REAL(KIND=JPRB) :: zndiffs, zpole, zfilt, zrhavg
REAL(KIND=JPRB),ALLOCATABLE :: zzp(:,:),ZGSPA3(:,:,:), ZGSPA2(:,:), &
 & ZSPA3(:,:,:), ZSPA2(:,:),ZSPAVG3(:,:,:), ZSPAVG2(:,:),ZFGSCNM(:,:), &
 & ZGP3(:,:,:), ZGP2(:,:,:), &
 & ZPSPEC(:,:),ZFCE(:,:), ZDIV(:,:), ZSP3MEM(:,:,:,:),ZSP2MEM(:,:,:),ZGTOVSCV(:,:), &
 & ZGPRH(:,:,:,:), ZSPQ(:,:)
REAL(KIND=JPRB) :: ZPA2JB(NSPEC2,NVA2D)
CHARACTER (LEN = 16) ::  clfile
LOGICAL :: LLEVI,LLEVN,LLEVZ
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

INTERFACE
#include "dir_trans.h"
END INTERFACE

#include "abor1.intfb.h"
#include "balomega.intfb.h"
#include "balnonlin.intfb.h"
#include "balstat.intfb.h"
#include "balverti.intfb.h"
#include "copy_spa2spec.intfb.h"
#include "copy_spec2spa.intfb.h"
#include "cvargptl.intfb.h"
#include "eigenmd.intfb.h"
#include "gatherspa.intfb.h"
#include "gprh.intfb.h"
#include "gppre.intfb.h"
#include "qneglim.intfb.h"
#include "readvec.intfb.h"
#include "read_spec.intfb.h"
#include "scalefe.intfb.h"
#include "sc2wrg.intfb.h"
#include "sqrtfe.intfb.h"
#include "stepo.intfb.h"
#include "sujbwavvc.intfb.h"
#include "sujbwavwri.intfb.h"
#include "suprffce.intfb.h"
#include "transinv_wavelet.intfb.h"
#include "wavxform.intfb.h"
#include "write_spec.intfb.h"

#include "fjbchvar.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUJBWAVGEN',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

9990 FORMAT (' ALLOCATED MEMORY FOR FORECAST DIFFERENCES',8(1X,I8))


IPTJBQ=HUGE(IPTJBQ)
DO JFIELD=1,N_SPJB_VARS
  IF (SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBQ) THEN
    IPTJBQ = SPJB_VARS_INFO(JFIELD)%IPTJB
  ENDIF
ENDDO
  
!       Allocate memory to store the vectors

INFCDIFFS = (N_BGMEMBERS-1)*N_BGDATES

IF (LJBWFDMEM) THEN
  ALLOCATE (ZSP3MEM(NFLEVL,NSPEC2,NVA3D,INFCDIFFS))
  ALLOCATE (ZSP2MEM(NSPEC2,NVA2D,INFCDIFFS))
ELSE
  ALLOCATE (ZSP3MEM(NFLEVL,NSPEC2,NVA3D,2))
  ALLOCATE (ZSP2MEM(NSPEC2,NVA2D,2))
ENDIF

WRITE (NULOUT,9990) SIZE(ZSP3MEM),SHAPE(ZSP3MEM)
WRITE (NULOUT,9990) SIZE(ZSP2MEM),SHAPE(ZSP2MEM)

IF (L_JBVCOORD) ALLOCATE (BLTOP(NGPTOT))

!       Calculate the background differences and the mean background difference

WRITE (NULOUT,*) 'Calculating background differences and the mean background difference'

ALLOCATE (ZSPAVG3(NFLEVL,NSPEC2,NVA3D))
ALLOCATE (ZSPAVG2(NSPEC2,NVA2D))

ZSPAVG3(:,:,:) = 0.0_JPRB
ZSPAVG2  (:,:) = 0.0_JPRB

SPJB = 0.0_JPRB
! ZPA2JB is always allocated while SPJB%SP2D is only present
! on procs that have surface pressure. It would be cleaner to
! do 2D work only on these procs... YT
ZPA2JB(:,:) = 0.0_JPRB

!       Zero FCEBUF

ALLOCATE (ZFCE(NPROMA,NOFCEF))

ipct=1
do jkglo=1,NGPTOT,NPROMA
  istc=1
  iendc=min(NPROMA,NGPTOT-jkglo+1)
  zfce(:,:)=0.0_JPRB
  call SC2WRG (FCEBUF,ipct,jkglo,istc,iendc,zfce)
enddo

DEALLOCATE (ZFCE)

IF (.NOT.LJBWFDMEM) ifl = 1

IF (LJB_NONLINEAR_CVHUM) THEN
  irh=1

  INGPBLKS = (NGPTOT+NPROMA-1)/NPROMA
  ALLOCATE (ZGPRH(NPROMA,NFLEVG,INGPBLKS,3))
ENDIF

DO jdate=1,N_BGDATES
  DO jmember=1,N_BGMEMBERS

!   read a background state

    clfile = CINBGSTATES
    WRITE (clfile(7:16),'(''m'',I3.3,''_d'',I3.3,'' '')') jmember,jdate

    WRITE (NULOUT,*) 'reading member ',jmember,' date ',jdate,' from file ',clfile
    CALL READVEC  (clfile)

!   calculate pressure on Jb vertical levels

    IF (L_JBVCOORD) THEN
      SP7A3(:,:,:) = SPJB%SP3D(:,:,:)
      SP7A2(:,:)   = ZPA2JB(:,:)
      CALL ABOR1 ('SUJBWAVGEN: BROKEN: CONVERT JB VERT COORD TO USE SPA3JB/ZPA2JB')
      CALL STEPO('0IB00H000')
    ENDIF

!   apply the balance operator

    IF (.NOT.LJB_UNIVARIATE) THEN
      IF (LJB_OMEGA_BALANCE) THEN
        ALLOCATE (ZDIV(NFLEVL,NSPEC2))

        IF (.NOT.(ASSOCIATED(SPJB%VOR).AND.ASSOCIATED(SPJB%TEM).AND. &
          &       ASSOCIATED(SPJB%DIV))) THEN
          CALL ABOR1('SUJBWAVGEN: LJB_OMEGA_BALANCE REQUIRES VOR, T AND DIV IN JB')
        ENDIF

        CALL BALOMEGA (SPJB%VOR,SPJB%TEM,ZDIV)
        SPJB%DIV(:,:) = SPJB%DIV(:,:) - ZDIV(:,:)

        DEALLOCATE (ZDIV)
      ENDIF

      ALLOCATE (zzp(NFLEVG,NSPEC2))

      IF (LJB_NONLINEAR_BALANCE) THEN
        IF (.NOT.(ASSOCIATED(SPJB%VOR))) THEN
          CALL ABOR1('SUJBWAVGEN: BALNONLIN REQUIRES VORTICITY IN JB')
        ENDIF
        CALL BALNONLIN(SPJB%VOR,ZZP)
      ELSE
        IF (.NOT.(ASSOCIATED(SPJB%VOR).AND.ASSOCIATED(SPJB%DIV))) THEN
          CALL ABOR1('SUJBWAVGEN: BALSTAT REQUIRES VOR AND DIV IN JB')
        ENDIF
        CALL BALSTAT (NFLEVL,NSMAX,NASM0,NSPEC2,SPJB%VOR,SPJB%DIV, &
                    & ZZP,BFACT1,BFACT2)
      ENDIF

      IF (.NOT.(ASSOCIATED(SPJB%TEM).AND.ASSOCIATED(SPJB%SPR))) THEN
        CALL ABOR1('SUJBWAVGEN: BALVERTI REQUIRES T AND LNSP IN JB')
      ENDIF
      IF (NPSP==1) SPJB%SP2D=ZPA2JB
      CALL BALVERTI (ZZP,SPJB)
      IF (NPSP==1) ZPA2JB=SPJB%SP2D

      DEALLOCATE (zzp)
    ENDIF

!   Apply non-linear change of variable for humidity

    IF (LJB_NONLINEAR_CVHUM) THEN

!      Convert current fields to relative humidity

      CALL CALC_GPRH (ZGPRH(:,:,:,irh))

!      Normalize the 2nd member of the difference pair (current bg state)

      IF (jmember>1) THEN
        DO JKGLO=1,NGPTOT,NPROMA
          ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
          IBL=(JKGLO-1)/NPROMA+1
          DO JLEV=1,NFLEVG
            DO JROF=1,ICEND
              ZRHAVG = 0.5*(ZGPRH(JROF,JLEV,IBL,irh) + ZGPRH(JROF,JLEV,IBL,3-irh))
              ZGPRH(JROF,JLEV,IBL,3) = ZGPRH(JROF,JLEV,IBL,irh)/FQSIGMA(JLEV,ZRHAVG)
            ENDDO
          ENDDO
        ENDDO

        IF (.NOT.(ASSOCIATED(SPJB%HUM))) THEN
          CALL ABOR1('SUJBWAVGEN: LJB_NONLINEAR_CVHUM REQUIRES Q IN JB')
        ENDIF
        CALL DIR_TRANS (PGP=ZGPRH(:,:,:,3), PSPSCALAR=SPJB%HUM, &
                      & KPROMA=NPROMA, KVSETSC=NBSETLEV)
      ENDIF

!      Normalize the 1st member of the difference pair (previous bg state)

      IF (jmember==2) THEN
        DO JKGLO=1,NGPTOT,NPROMA
          ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
          IBL=(JKGLO-1)/NPROMA+1
          DO JLEV=1,NFLEVG
            DO JROF=1,ICEND
              ZRHAVG = 0.5*(ZGPRH(JROF,JLEV,IBL,irh) + ZGPRH(JROF,JLEV,IBL,3-irh))
              ZGPRH(JROF,JLEV,IBL,3) = ZGPRH(JROF,JLEV,IBL,3-irh)/FQSIGMA(JLEV,ZRHAVG)
            ENDDO
          ENDDO
        ENDDO

        ALLOCATE (ZSPQ(NFLEVL,NSPEC2))
        CALL DIR_TRANS (PGP=ZGPRH(:,:,:,3), PSPSCALAR=ZSPQ, &
                      & KPROMA=NPROMA, KVSETSC=NBSETLEV)

        ZSP3MEM(:,:,IPTJBQ,3-ifl) = ZSPQ
        DEALLOCATE (ZSPQ)
      ENDIF

      irh = 3-irh
    ENDIF

!   interpolate onto Jb vertical levels

    IF (L_JBVCOORD) THEN
      CALL ABOR1 ('SUJBWAVGEN: BROKEN: CONVERT TO USE SPA3JB/ZPA2JB')
      CALL STEPO ('0AA00NAA0')
    ENDIF

!   save current background state

    IF (jmember<N_BGMEMBERS) THEN
      IF (LJBWFDMEM) ifl = jmember + (N_BGMEMBERS-1)*(jdate-1)

      ZSP3MEM(:,:,:,ifl) = SPJB%SP3D(:,:,:)
      ZSP2MEM(:,:,ifl)   = ZPA2JB(:,:)
    ENDIF

!   calculate difference from previous state, 
!   and update mean difference using the running-mean formula

    IF (.NOT.LJBWFDMEM) ifl = 3-ifl

    IF (jmember>1) THEN
      inavg = jmember-1  + (N_BGMEMBERS-1)*(jdate-1)

      IF (LJBWFDMEM) ifl = inavg

      ZSP3MEM(:,:,:,ifl) = SPJB%SP3D(:,:,:) - ZSP3MEM(:,:,:,ifl)
      ZSP2MEM(:,:,ifl)   = ZPA2JB(:,:)      - ZSP2MEM(:,:,ifl)

      ZSPAVG3(:,:,:) = ZSPAVG3(:,:,:) &
                    & +(ZSP3MEM(:,:,:,ifl)-ZSPAVG3(:,:,:))/REAL(inavg,JPRB)
      ZSPAVG2  (:,:) = ZSPAVG2  (:,:) &
                    & +(ZSP2MEM(:,:,ifl)  -ZSPAVG2(:,:)  )/REAL(inavg,JPRB)

      IF (.NOT.LJBWFDMEM) THEN
        CALL WRITETMP (inavg,ifl)
      ENDIF
    ENDIF
  ENDDO
ENDDO

IF (LJB_NONLINEAR_CVHUM) THEN
  DEALLOCATE (ZGPRH)
ENDIF


IF (.NOT.LJBWFDMEM) THEN
  DEALLOCATE (ZSP3MEM)
  DEALLOCATE (ZSP2MEM)
  WRITE (NULOUT,'('' DEALLOCATED ZSP3MEM AND ZSP2MEM'')')

  ALLOCATE (ZSP3MEM(NFLEVL,NSPEC2,NVA3D,1))
  ALLOCATE (ZSP2MEM(NSPEC2,NVA2D,1))
  WRITE (NULOUT,9990) SIZE(ZSP3MEM),SHAPE(ZSP3MEM)
  WRITE (NULOUT,9990) SIZE(ZSP2MEM),SHAPE(ZSP2MEM)
ENDIF

!       Subtract the mean difference from the differences,
!       and calculate the gridpoint standard deviations

WRITE (NULOUT,*) 'Calculate Sample Gridpoint Standard Deviations'


DO j=1,INFCDIFFS
  IF (LJBWFDMEM) THEN
    ifl = j
  ELSE
    ifl = 1
    CALL READTMP (j,ifl) ! initialise ZSP3MEM and ZSP2MEM
  ENDIF

  ZSP3MEM(:,:,:,ifl) = ZSP3MEM(:,:,:,ifl) - ZSPAVG3(:,:,:)
  ZSP2MEM(:,:,ifl)   = ZSP2MEM(:,:,ifl)   - ZSPAVG2(:,:)

  IF (.NOT.LJBWFDMEM) THEN
    CALL WRITETMP (j,ifl)
  ENDIF

  SPJB%SP3D(:,:,:) = ZSP3MEM(:,:,:,ifl)
  ZPA2JB(:,:)      = ZSP2MEM(:,:,ifl)
  SPJB%SP1D(:,:)   = 0.0_JPRB
  CALL CVARGPTL ('S',0,SPJB%SP3D,ZPA2JB,SPJB%SP1D)
ENDDO

DEALLOCATE (ZSPAVG3)
DEALLOCATE (ZSPAVG2)

zndiffs=1.0_JPRB/REAL(INFCDIFFS-1,JPRB)
CALL SCALEFE (zndiffs)
CALL SQRTFE

!       Calculate the horizontal correlations and vertical covariances

WRITE (NULOUT,*) 'Calculate Horizontal and Vertical Correlations'

ILEN=0
DO JFIELD=1,N_SPJB_VARS
  IF (SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN
    ILEN=ILEN+1
  ELSE
    ILEN=ILEN+NFLEVG
  ENDIF
ENDDO
ALLOCATE (ZFGSCNM(ILEN,0:NSMAX))
ZFGSCNM(:,:) = 0.0_JPRB

DO j=1,INFCDIFFS
  IF (LJBWFDMEM) THEN
    ifl = j
  ELSE
    ifl = 1
    CALL READTMP (j,ifl)
  ENDIF

  SPJB%SP3D(:,:,:) = ZSP3MEM(:,:,:,ifl)
  ZPA2JB(:,:)      = ZSP2MEM(:,:,ifl)
  SPJB%SP1D(:,:)   = 0.0_JPRB

!   normalize background difference by background error standard deviation

  CALL CVARGPTL ('G',0,SPJB%SP3D,ZPA2JB,SPJB%SP1D)

!   accumulate the power spectrum

  ALLOCATE (ZGSPA3(NFLEVG,NSPEC2G,NVA3D))
  ALLOCATE (ZGSPA2(NSPEC2G,NVA2D))

  IF (NPROC > 1) THEN
    IF(LTOVSCV) THEN
      ALLOCATE(ZGTOVSCV(NVATOVLENG,NVATOVV))
    ELSE
      ALLOCATE(ZGTOVSCV(0,0))
    ENDIF

    CALL GATHERSPA (ZGSPA3,ZGSPA2,ZGTOVSCV,SPJB%SP3D,ZPA2JB)

    DEALLOCATE(ZGTOVSCV)
  ELSE
    ZGSPA3(:,:,:) = SPJB%SP3D(:,:,:)
    ZGSPA2(:,:)   = ZPA2JB(:,:)
  ENDIF

  IOFF=0
  DO JFIELD=1,N_SPJB_VARS
    IPTJB = SPJB_VARS_INFO(JFIELD)%IPTJB

    IF (SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN
      inm=0
      DO jn=0,NSMAX
        DO jm=-jn,jn
          inm=inm+1
          ZFGSCNM(IOFF+1,jn) = ZFGSCNM(IOFF+1,jn)&
           & + (1.0_JPRB+REAL(MIN(1,ABS(jm)),JPRB) )&
           & *(ZGSPA2(NSPINDXG(inm),IPTJB)**2)  
        ENDDO
      ENDDO
      IOFF=IOFF+1
    ELSE
      DO jlev=1,NFLEVG
        inm=0
        DO jn=0,NSMAX
          DO jm=-jn,jn
            inm=inm+1
            ZFGSCNM(IOFF+jlev,jn) = ZFGSCNM(IOFF+jlev,jn)&
             & + (1.0_JPRB+REAL(MIN(1,ABS(jm)),JPRB) )&
             & *(ZGSPA3(jlev,NSPINDXG(inm),IPTJB)**2)  
          ENDDO
        ENDDO
      ENDDO
      IOFF=IOFF+NFLEVG
    ENDIF
  ENDDO

  DEALLOCATE (ZGSPA3)
  DEALLOCATE (ZGSPA2)

!   calculate the vertical covariance matrices 

  ALLOCATE (ZSPA3(NFLSUR,NSPEC2,NVA3D))
  ALLOCATE (ZSPA2(NSPEC2,NVA2D))

  ZSPA3(:,:,:) = SPJB%SP3D(:,:,:)
  ZSPA2(:,:)   = ZPA2JB(:,:)

  DO JSCALE=1,N_WAVELET_SCALES+1
    SPJB%SP3D(:,:,:) = ZSPA3(:,:,:)
    ZPA2JB(:,:)      = ZSPA2(:,:)
    CALL WAVXFORM (JSCALE,SPJB%SP3D,ZPA2JB)

    zpole = 0._JPRB
    DO jn=0,NSMAX
      IF (JSCALE > N_WAVELET_SCALES) THEN
        zfilt = WAVELET_FILTERS(JN,N_WAVELET_SCALES)
      ELSEIF (JSCALE == 1) THEN
        zfilt = 1.0_JPRB-WAVELET_FILTERS(JN,JSCALE)
      ELSE
        zfilt = (1.0_JPRB-WAVELET_FILTERS(JN,JSCALE))&
         & *WAVELET_FILTERS(JN,JSCALE-1)  
      ENDIF
      zpole = zpole + zfilt*REAL( 2*JN +1, JPRB)
    ENDDO
    zpole = 1.0_JPRB/SQRT(zpole)

    SPJB%SP3D(:,:,:) = SPJB%SP3D(:,:,:) * zpole
    ZPA2JB(:,:)      = ZPA2JB(:,:) * zpole

!!  This should be faster, but is very slow!
!!    IF (WAVELET_VCORS(JSCALE,1)%NPTOTG == 1) THEN
!!      CALL SUJBWAVVC_SP (JSCALE)
!!    ELSE
      IGPTOT = GRID_DEFINITION(JSCALE)%NGPTOT
      IMAXFLDS = NFLEVG*NVA3D+NVA2D
      INGPBLKS = (IGPTOT+NPROMA-1)/NPROMA

      ALLOCATE (ZGP3(NPROMA,NFLEVG*NVA3D,INGPBLKS))
      ALLOCATE (ZGP2(NPROMA,NVA2D,INGPBLKS))

      CALL TRANSINV_WAVELET (JSCALE, SPJB%SP3D, ZPA2JB, ZGP3, ZGP2)

      DO JKGLO=1,IGPTOT,NPROMA
        ICEND=MIN(NPROMA,IGPTOT-JKGLO+1)
        IBL=(JKGLO-1)/NPROMA+1
        IOFF=JKGLO

        CALL SUJBWAVVC (JSCALE,ICEND, &
         & GRID_DEFINITION(JSCALE)%GELAM(IOFF:),&
         & GRID_DEFINITION(JSCALE)%GELAT(IOFF:),&
         & ZGP3(1,1,IBL), ZGP2(1,1,IBL))
      ENDDO

      DEALLOCATE (ZGP2)
      DEALLOCATE (ZGP3)
!!    ENDIF

    CALL MPL_BARRIER (CDSTRING='SUJBWAVGEN')

  ENDDO

  DEALLOCATE (ZSPA3)
  DEALLOCATE (ZSPA2)
ENDDO

!      Normalize to get the correlation power spectrum

DO j=1,ILEN
  zpole = 0._JPRB
  DO jn=0,NSMAX
    zpole = zpole + ZFGSCNM(j,jn)
  ENDDO
  ZFGSCNM(j,:) = ZFGSCNM(j,:) / zpole
ENDDO

!       Calculate the global mean variance

CALL SUPRFFCE

IFCEBO3 = HUGE(IFCEBO3)
DO JFIELD=1,N_SPJB_VARS
  IF (SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBO3) THEN
    IFCEBO3 = SPJB_VARS_INFO(JFIELD)%IPTFCE
  ENDIF
ENDDO

DO JFIELD=1,N_SPJB_VARS
  IPTJB  = SPJB_VARS_INFO(JFIELD)%IPTJB
  IPTFCE = SPJB_VARS_INFO(JFIELD)%IPTFCE

  IF (SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN
    FCEMN2D(IPTJB)   = FCEIMN(IPTFCE)
  ELSE
    FCEMN3D(:,IPTJB) = FCEIMN(IPTFCE:IPTFCE+NFLEVG-1)
  ENDIF
ENDDO

!       Calculate the covariance power spectrum as the product of the
!       correlation power spectrum and the global mean variance

ALLOCATE (ZPSPEC(SIZE(ZFGSCNM,1),0:NSMAX))

IOFF=0
DO JFIELD=1,N_SPJB_VARS
  IPTJB = SPJB_VARS_INFO(JFIELD)%IPTJB

  IF (SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN
    ZPSPEC(1+IOFF,:) = ZFGSCNM(1+IOFF,:) * FCEMN2D(IPTJB)**2
    IOFF=IOFF+1
  ELSE
    DO jlev=1,NFLEVG
      ZPSPEC(jlev+IOFF,:) = ZFGSCNM(jlev+IOFF,:) * FCEMN3D(jlev,IPTJB)**2
    ENDDO
    IOFF=IOFF+NFLEVG
  ENDIF
ENDDO

!       Convert the correlation power spectrum to a modal spectrum,
!       and take the inverse square root - as required by JGHCOR.

DO j=1,ILEN
  DO jn=0,NSMAX
    ZFGSCNM(j,jn) = SQRT( REAL(2*jn+1,JPRB) / ZFGSCNM(j,jn) )
  ENDDO
ENDDO

!       Copy ZFGSCNM to their proper places in FGSCNM

IOFF=0
DO JFIELD=1,N_SPJB_VARS
  IPTJB = SPJB_VARS_INFO(JFIELD)%IPTJB

  IF (SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN
    FGSCNM2D(:,IPTJB) = ZFGSCNM(IOFF+1,:)
    IOFF=IOFF+1
  ELSE
    FGSCNM3D(1:NFLEVG,:,IPTJB) = ZFGSCNM(IOFF+1:IOFF+NFLEVG,:)
    IOFF=IOFF+NFLEVG
  ENDIF
ENDDO

DEALLOCATE (ZFGSCNM)

!       Deallocate memory for input vectors

DEALLOCATE (ZSP3MEM)
DEALLOCATE (ZSP2MEM)

IF (ALLOCATED(BLTOP)) DEALLOCATE (BLTOP)

!       Covariance matrices have been calculated on each PE from the
!       grid columns owned by the PE. Merge the matrices to get the
!       covariance calculated from all contributing grid points.
!       Then calculate eigenvalues and eigenvectors.

DO JFIELD=1,N_SPJB_VARS
  DO JSCALE=1,N_WAVELET_SCALES+1
    IF (SPJB_VARS_INFO(JFIELD)%IGRIBCODE/=NGRBLNSP) THEN
      CALL MERGE_VCOR          (WAVELET_VCORS(JSCALE,JFIELD))
      CALL EIGENDECOMPOSE_VCOR (WAVELET_VCORS(JSCALE,JFIELD))
    ENDIF
  ENDDO
ENDDO

!       Write out the background error statistics

CALL SUJBWAVWRI (ZPSPEC)

DEALLOCATE (ZPSPEC)

! Put 2D field back in SPJB
IF (NPSP==1) SPJB%SP2D=ZPA2JB

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUJBWAVGEN',1,ZHOOK_HANDLE)

CONTAINS

!     ------------------------------------------------------------------

SUBROUTINE MERGE_VCOR (YD_CV)

!  MERGE_VCOR - Merges covariance matrices calculated by different PEs.

USE YOMMP,      ONLY : MYPROC, NPRCIDS
USE YOMMPI,     ONLY : MREALT
USE YOMCT0,     ONLY : NPROC
USE YOMTAG,     ONLY : MTAGFCE

TYPE (WAVELET_VCOR_STRUCT), INTENT(INOUT) :: YD_CV

REAL(KIND=JPRB) :: ZMSG(1+YD_CV%NLEVS*(YD_CV%NLEVS+1))
INTEGER(KIND=JPIM) :: J, JPROC, ITAG, IL, INY, INX, JI, JJ
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!        Loop over all matrices.

IF (LHOOK) CALL DR_HOOK('SUJBWAVGEN:MERGE_VCOR',0,ZHOOK_HANDLE)
DO J=1,YD_CV%NPTOTG
  IF (YD_CV%LPELIST(J,MYPROC)) THEN
    IF (YD_CV%MASTERPE(J)/=MYPROC) THEN
!        Send my contribution to the master.
      ITAG=MTAGFCE+J
      DO JJ=1,YD_CV%NLEVS
        DO JI=1,YD_CV%NLEVS
          ZMSG(JI+(JJ-1)*YD_CV%NLEVS) = YD_CV%MATS(JI,JJ,YD_CV%INDEXG2L(J))
        ENDDO
        ZMSG(JJ+YD_CV%NLEVS*YD_CV%NLEVS) = YD_CV%SAMPAV(JJ,YD_CV%INDEXG2L(J))
      ENDDO
      ZMSG(1+YD_CV%NLEVS*(YD_CV%NLEVS+1)) = YD_CV%NSAMPS(YD_CV%INDEXG2L(J))
      CALL MPL_SEND (ZMSG(:),KDEST=NPRCIDS(YD_CV%MASTERPE(J)), &
       & KTAG=ITAG, CDSTRING='SUJBWAVGEN:MERGE_VCOR')  
    ELSE

!        Recieve contributions and update the matrix.
      ITAG=MTAGFCE+J
      DO JPROC=1,NPROC
        IF (JPROC/=MYPROC .AND. YD_CV%LPELIST(J,JPROC)) THEN
          CALL MPL_RECV (ZMSG(:),KSOURCE=NPRCIDS(JPROC), KTAG=ITAG, &
           & CDSTRING='SUJBWAVGEN:MERGE_VCOR')  
          IL = YD_CV%INDEXG2L(J)
          INX = YD_CV%NSAMPS(IL)
          INY = NINT(ZMSG(1+YD_CV%NLEVS*(YD_CV%NLEVS+1)))

          IF (INY > 0) THEN
            DO JJ=1,YD_CV%NLEVS
              DO JI=1,YD_CV%NLEVS
                YD_CV%MATS (JI,JJ,IL) = &
                 & ( REAL(INX,JPRB)*YD_CV%MATS (JI,JJ,IL)       &
                 & +REAL(INY,JPRB)*ZMSG(JI+(JJ-1)*YD_CV%NLEVS) &
                 & ) / REAL(INX+INY,JPRB)                     &
                 & + (REAL(INX*INY,JPRB)/REAL((INX+INY)*(INX+INY),JPRB)) &
                 & *(YD_CV%SAMPAV(JI,IL) - ZMSG(JI+YD_CV%NLEVS*YD_CV%NLEVS)) &
                 & *(YD_CV%SAMPAV(JJ,IL) - ZMSG(JJ+YD_CV%NLEVS*YD_CV%NLEVS))  
              ENDDO
            ENDDO

            DO JJ=1,YD_CV%NLEVS
              YD_CV%SAMPAV(JJ,IL) = &
               & ( REAL(INX,JPRB)*YD_CV%SAMPAV(JJ,IL)             &
               & +REAL(INY,JPRB)*ZMSG(JJ+YD_CV%NLEVS*YD_CV%NLEVS)  &
               & ) / REAL(INX+INY,JPRB)  
            ENDDO

          ENDIF

          YD_CV%NSAMPS(IL) = YD_CV%NSAMPS(IL) + INY
        ENDIF
      ENDDO
    ENDIF
  ENDIF
ENDDO

IF (LHOOK) CALL DR_HOOK('SUJBWAVGEN:MERGE_VCOR',1,ZHOOK_HANDLE)
END SUBROUTINE MERGE_VCOR

!     ------------------------------------------------------------------

SUBROUTINE EIGENDECOMPOSE_VCOR (YD_CV)

!           Calculate the eigendecomposition of the covariance matrices.
!           Only the master PE for each matrix does this.

USE YOMMP,      ONLY : MYPROC, NPRCIDS

TYPE (WAVELET_VCOR_STRUCT), INTENT(INOUT) :: YD_CV

INTEGER(KIND=JPIM) :: JMAT, JJ, JG

REAL(KIND=JPRB) :: ZMAT(YD_CV%NLEVS,YD_CV%NLEVS),ZMODES(YD_CV%NLEVS,YD_CV%NLEVS),&
 & ZEVALS(YD_CV%NLEVS)  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "eigenmd.intfb.h"

IF (LHOOK) CALL DR_HOOK('SUJBWAVGEN:EIGENDECOMPOSE_VCOR',0,ZHOOK_HANDLE)
DO JG=1,YD_CV%NPTOTG
  IF (YD_CV%MASTERPE(JG)==MYPROC) THEN
    JMAT=YD_CV%INDEXG2L(JG)

    IF (YD_CV%NSAMPS(JMAT)<YD_CV%NLEVS) THEN
      WRITE (NULOUT,*) 'SAMPLE SIZE TOO SMALL. SINGULAR COVARIANCE MATRIX'
      WRITE (NULOUT,*) 'GLOBAL MATRIX NUMBER=',JG, &
       & 'SAMPLE SIZE=',YD_CV%NSAMPS(JMAT)  
      CALL ABOR1 ('SUJBWAVGEN:EIGENDECOMPOSE_VCOR: SAMPLE SIZE TOO SMALL. SINGULAR COVARIANCE MATRIX')
    ENDIF

    ZMAT(:,:) = YD_CV%MATS(:,:,JMAT)
    CALL EIGENMD(ZMAT,ZMODES,ZEVALS,YD_CV%NLEVS,LLEVI,LLEVN,LLEVZ)

    IF (LLEVI) THEN
      WRITE(NULERR,*) ' SUJBWAVGEN:EIGENDECOMPOSE_VCOR: ZMAT has at least one not real eigenvalue.'
      WRITE(NULERR,*) ' for JG =',JG
    ENDIF
    IF (LLEVI) CALL FLUSH(NULERR)
    IF (LLEVI) CALL ABOR1(' SUJBWAVGEN:EIGENDECOMPOSE_VCOR: ABOR1 nr 1a')

    ! * case LLEVN.OR.LLEVZ:
    IF (MINVAL(ZEVALS(:)) <= 0.0_JPRB) THEN
      WRITE (NULOUT,*) 'COVAR. MATRIX NOT POSITIVE DEFINITE'
      WRITE (NULOUT,*) 'SCALE=',JSCALE,' GLOBAL MATRIX NUMBER=',JG, &
       & ' SAMPLE SIZE=',YD_CV%NSAMPS(JMAT), &
       & ' EIGENVALUES=',ZEVALS(:)  
      DO JJ=1,YD_CV%NLEVS
        WRITE (NULOUT,*) YD_CV%MATS(JJ,:,JMAT)
      ENDDO
      CALL ABOR1('SUJBWAVGEN:EIGENDECOMPOSE_VCOR: COVARIANCE MATRIX NOT POSITIVE DEFINITE')
    ENDIF

    YD_CV%MATS(:,:,JMAT)=ZMODES(:,:)
    YD_CV%EVALS(:,JMAT) =ZEVALS(:)
  ENDIF
ENDDO

IF (LHOOK) CALL DR_HOOK('SUJBWAVGEN:EIGENDECOMPOSE_VCOR',1,ZHOOK_HANDLE)

END SUBROUTINE EIGENDECOMPOSE_VCOR

!     ------------------------------------------------------------------

SUBROUTINE WRITETMP (kfl,kslot)

! Write ZSP3MEM(:,:,:,kslot) and ZSP2MEM(:,:,kslot) to temporary files

USE SPECTRAL_FIELDS, ONLY : SPECTRAL_FIELD, ALLOCATE_SPEC, DEALLOCATE_SPEC

INTEGER(KIND=JPIM), INTENT(IN) ::kfl,kslot

INTEGER(KIND=JPIM) :: igribsp(NVA3D+NVA2D),jfield,i
REAL(KIND=JPRB)    :: ZSP1D(NFLEVL,0)

TYPE(SPECTRAL_FIELD) :: YL_SPEC

CHARACTER (LEN = 16) ::  CLTMPFILE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('SUJBWAVGEN:WRITETMP',0,ZHOOK_HANDLE)

i=1
do jfield=1,N_SPJB_VARS
  IF (.NOT.SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN
    igribsp(i) = SPJB_VARS_INFO(JFIELD)%IGRIBCODE
    i=i+1
  ENDIF
enddo
do jfield=1,N_SPJB_VARS
  IF (SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN
    igribsp(i) = SPJB_VARS_INFO(JFIELD)%IGRIBCODE
    i=i+1
  ENDIF
enddo

CLTMPFILE = 'sujbwavgen_DNNN_'
WRITE (CLTMPFILE(13:15),'(I3.3)') kfl

CALL ALLOCATE_SPEC (YL_SPEC,NSMAX,NSMAX,NVA3D,NVA2D,0,igribsp)
CALl COPY_SPA2SPEC (NVA3D,NVA2D,0,ZSP3MEM(:,:,:,kslot),ZSP2MEM(:,:,kslot), &
                  & ZSP1D,YL_SPEC)
CALL WRITE_SPEC (CLTMPFILE, YL_SPEC, .TRUE., LDGRIB=.false.)
CALL DEALLOCATE_SPEC(YL_SPEC)

IF (LHOOK) CALL DR_HOOK('SUJBWAVGEN:WRITETMP',1,ZHOOK_HANDLE)

END SUBROUTINE WRITETMP

!     ------------------------------------------------------------------

SUBROUTINE READTMP (kfl,kslot)

! Read ZSP3MEM(:,:,:,kslot) and ZSP2MEM(:,:,kslot) from temporary files

USE YOMGRB, ONLY: NGRBVO, NGRBD, NGRBT, NGRBQ, NGRBO3, NGRBLNSP
USE SPECTRAL_FIELDS, ONLY : SPECTRAL_FIELD, ALLOCATE_SPEC, DEALLOCATE_SPEC

INTEGER(KIND=JPIM), INTENT(IN) :: kfl,kslot

INTEGER(KIND=JPIM) :: igribsp(NVA3D+NVA2D),jfield,i
REAL(KIND=JPRB)    :: ZSP1D(NFLEVL,0)

TYPE(SPECTRAL_FIELD) :: YL_SPEC

CHARACTER (LEN = 16) ::  CLTMPFILE
INTEGER(KIND=JPIM) :: ISTEP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('SUJBWAVGEN:READTMP',0,ZHOOK_HANDLE)

i=1
do jfield=1,N_SPJB_VARS
  IF (.NOT.SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN
    igribsp(i) = SPJB_VARS_INFO(JFIELD)%IGRIBCODE
    i=i+1
  ENDIF
enddo
do jfield=1,N_SPJB_VARS
  IF (SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN
    igribsp(i) = SPJB_VARS_INFO(JFIELD)%IGRIBCODE
    i=i+1
  ENDIF
enddo

CLTMPFILE = 'sujbwavgen_DNNN_'
WRITE (CLTMPFILE(13:15),'(I3.3)') kfl

CALL ALLOCATE_SPEC (YL_SPEC,NSMAX,NSMAX,NVA3D,NVA2D,0,igribsp)
ISTEP=1
CALL READ_SPEC (CLTMPFILE, YL_SPEC, ISTEP, LDGRIB=.false.)
CALl COPY_SPEC2SPA (NVA3D,NVA2D,0,YL_SPEC,ZSP3MEM(:,:,:,kslot), &
                  & ZSP2MEM(:,:,kslot),ZSP1D)
CALL DEALLOCATE_SPEC(YL_SPEC)

IF (LHOOK) CALL DR_HOOK('SUJBWAVGEN:READTMP',1,ZHOOK_HANDLE)
END SUBROUTINE READTMP

!     ------------------------------------------------------------------

SUBROUTINE CALC_GPRH (PGPRH)

USE YOMGEM, ONLY: VBH, VAH

REAL(KIND=JPRB), INTENT(OUT) :: PGPRH(NPROMA,NFLEVG,(NGPTOT+NPROMA-1)/NPROMA)

REAL(KIND=JPRB) :: ZPRSH(NPROMA,0:NFLEVG), ZPRSF(NPROMA,NFLEVG), ZES(NPROMA,NFLEVG)
INTEGER(KIND=JPIM) :: IST
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('SUJBWAVGEN:CALC_GPRH',0,ZHOOK_HANDLE)

IMAXFLDS = NFLEVG*NVA3D+NVA2D
ALLOCATE (ZGP3(NPROMA,NFLEVG*NVA3D,(NGPTOT+NPROMA-1)/NPROMA))
ALLOCATE (ZGP2(NPROMA,NVA2D,(NGPTOT+NPROMA-1)/NPROMA))

CALL TRANSINV_WAVELET (0, SPJB%SP3D, ZPA2JB, ZGP3, ZGP2)

IT=HUGE(IT)
IQ=HUGE(IQ)
ISP=HUGE(ISP)
DO JFIELD=1,N_SPJB_VARS
  IF (SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBT) THEN
    IT=1+NFLEVG*(SPJB_VARS_INFO(JFIELD)%IPTJB-1)
  ELSEIF (SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBQ) THEN
    IQ=1+NFLEVG*(SPJB_VARS_INFO(JFIELD)%IPTJB-1)
  ELSEIF (SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBLNSP) THEN
    ISP = SPJB_VARS_INFO(JFIELD)%IPTJB
  ENDIF
ENDDO
IF (IT==HUGE(IT) .OR. IQ==HUGE(IQ) .OR. ISP==HUGE(ISP)) THEN
  CALL ABOR1 ('SUJBWAVGEN:CALC_GPRH: GPRH CALCULATION REQUIRES T, LNSP AND Q IN Jb')
ENDIF

DO JKGLO=1,NGPTOT,NPROMA
  IST=1
  ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
  IBL=(JKGLO-1)/NPROMA+1

!              PS

  DO JROF=1,ICEND
    ZPRSH(JROF,NFLEVG)= EXP(ZGP2(JROF,ISP,IBL))
  ENDDO

!              P(ETA)
  CALL GPPRE(NPROMA,IST,ICEND,NFLEVG,VAH,VBH,ZPRSH,ZPRSF)

!              RH
  CALL QNEGLIM (ZGP3(1,IQ,IBL),1,NPROMA,1,NFLEVG,IST,ICEND,1,NFLEVG)
  CALL GPRH(.FALSE.,NPROMA,IST,ICEND,NFLEVG,1.0_JPRB,0.0_JPRB,&
   & ZGP3(1,IQ,IBL), ZGP3(1,IT,IBL),ZPRSF,ZES,PGPRH(1,1,IBL))

ENDDO

DEALLOCATE (ZGP2)
DEALLOCATE (ZGP3)
IF (LHOOK) CALL DR_HOOK('SUJBWAVGEN:CALC_GPRH',1,ZHOOK_HANDLE)
END SUBROUTINE CALC_GPRH

!     ------------------------------------------------------------------
END SUBROUTINE SUJBWAVGEN
