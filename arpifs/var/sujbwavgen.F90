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

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN,     ONLY : NULOUT
USE YOMLAP,     ONLY : NASM0    ,NSPINDXG
USE YOMDIM,     ONLY : NFLEVL   ,NSMAX    ,NSPEC2,&
 & NSPEC2G  ,NFLEVG   ,NS3D, NS2D  ,NPROMA  ,NFD2D, NFTHER
USE YOMGEM,     ONLY : NGPTOT
USE YOMSP,      ONLY : SPA3     ,SPA2     ,SPVOR    ,SPDIV, SPT, SPQ, &
 & SP7A3   ,SP7A2
USE YOMJG,      ONLY : BFACT1   ,BFACT2   ,FGSCNM    ,FCEIMN ,NOFCEF   ,&
 & FCEMN, L_JBVCOORD  ,LJB_OMEGA_BALANCE, LJB_NONLINEAR_BALANCE, &
 & LJB_NONLINEAR_CVHUM
USE YOMCVA,     ONLY : NVA3D    ,NVA2D    ,NVATOVV
USE YOMCT0,     ONLY : NPROC    
USE YOMMPI   , ONLY : MREALT
USE YOMVAR   , ONLY : LTOVSCV
USE YOMFCEB  , ONLY : NFCEBVO  ,NFCEBQ   ,NFCEBTU  ,NFCEBD   ,NFCEBO3  ,&
 & NFCEBSPU ,FCEBUF   ,BLTOP  
USE YOMWAVELET, ONLY : LJBWFDMEM, CINBGSTATES  ,N_BGMEMBERS, N_BGDATES, &
 & N_WAVELET_SCALES, WAVELET_FILTERS, GRID_DEFINITION, &
 & VCORVO, VCORD, VCORTPS, VCORQ, VCORO3, WAVELET_VCOR_STRUCT  
USE MPL_MODULE, ONLY : MPL_SEND, MPL_RECV, MPL_BARRIER
USE YOM_YGFL , ONLY : YQ, YO3
USE YOMMP,      ONLY : NBSETLEV
USE YOMJBCHVAR , ONLY : RQT, RHMIN, RHSTD, O3MIN, O3STD
USE YOMTVRAD , ONLY : NVATOVLENG
IMPLICIT NONE

INTEGER(KIND=JPIM) ::      j, jfie, jlev, inm, jn, jm, jscale, ifl, inf3d ,&
 & ipct, jkglo, istc, iendc, jdate, jmember, infcdiffs, ivor, idiv, it, &
 & iq, io3, isp, imaxflds, ingpblks, ioff, ibl, icend, igptot, inavg, irh, jrof
REAL(KIND=JPRB) ::         zndiffs, zpole, zfilt, zrhavg
REAL(KIND=JPRB),ALLOCATABLE :: zzp(:,:),ZGSPA3(:,:,:), ZGSPA2(:,:), &
 & ZSPA3(:,:,:), ZSPA2(:,:),ZSPAVG3(:,:,:), ZSPAVG2(:,:),ZFGSCNM(:,:), ZGP(:,:,:), &
 & ZPSPEC(:,:),ZFCE(:,:), ZDIV(:,:), ZSP3MEM(:,:,:,:),ZSP2MEM(:,:,:),ZGTOVSCV(:,:), &
 & ZGPRH(:,:,:,:), ZSPQ(:,:)
CHARACTER (LEN = 16) ::  clfile
REAL(KIND=JPRB) :: ZHOOK_HANDLE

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
#include "eigenmd.intfb.h"
#include "gatherspa.intfb.h"
#include "gp_offsets.intfb.h"
#include "gprh.intfb.h"
#include "gppre.intfb.h"
#include "qneglim.intfb.h"
#include "readvec.intfb.h"
#include "read_spec.intfb.h"
#include "scalefe.intfb.h"
#include "sc2wrg.intfb.h"
#include "sqrtfe.intfb.h"
#include "stepo.intfb.h"
#include "stepotl.intfb.h"
#include "suallt.intfb.h"
#include "sujbwavvc.intfb.h"
#include "sujbwavvc_sp.intfb.h"
#include "sujbwavwri.intfb.h"
#include "suunlt.intfb.h"
#include "suprffce.intfb.h"
#include "transinv_wavelet.intfb.h"
#include "wavxform.intfb.h"
#include "write_spec.intfb.h"

#include "fjbchvar.h"

9990 FORMAT (' ALLOCATED MEMORY FOR FORECAST DIFFERENCES',8(1X,I8))

IF (LHOOK) CALL DR_HOOK('SUJBWAVGEN',0,ZHOOK_HANDLE)

!       Allocate memory to store the vectors

INFCDIFFS = (N_BGMEMBERS-1)*N_BGDATES

IF (LJBWFDMEM) THEN
  ALLOCATE (ZSP3MEM(NFLEVL,NSPEC2,NS3D,INFCDIFFS))
  ALLOCATE (ZSP2MEM(NSPEC2,NS2D,INFCDIFFS))
ELSE
  ALLOCATE (ZSP3MEM(NFLEVL,NSPEC2,NS3D,2))
  ALLOCATE (ZSP2MEM(NSPEC2,NS2D,2))
ENDIF

WRITE (NULOUT,9990) SIZE(ZSP3MEM),SHAPE(ZSP3MEM)
WRITE (NULOUT,9990) SIZE(ZSP2MEM),SHAPE(ZSP2MEM)

IF (L_JBVCOORD) ALLOCATE (BLTOP(NGPTOT))

!       Calculate the background differences and the mean background difference

WRITE (NULOUT,*) 'Calculating background differences and the mean background difference'

ALLOCATE (ZSPAVG3(NFLEVL,NSPEC2,NS3D))
ALLOCATE (ZSPAVG2(NSPEC2,NS2D))

ZSPAVG3(:,:,:) = 0.0_JPRB
ZSPAVG2  (:,:) = 0.0_JPRB

SPA3(:,:,:)     = 0.0_JPRB
SPA2(:,1:NFD2D) = 0.0_JPRB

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
      SP7A3(:,:,:) = SPA3(:,:,:)
      SP7A2(:,1:NFD2D)   = SPA2(:,1:NFD2D)
      CALL STEPO('0IB00H000')
    ENDIF

!   apply the balance operator

    IF (LJB_OMEGA_BALANCE) THEN
      ALLOCATE (ZDIV(NFLEVL,NSPEC2))

      CALL BALOMEGA (SPVOR,SPT,ZDIV)
      SPDIV(:,:) = SPDIV(:,:) - ZDIV(:,:)

      DEALLOCATE (ZDIV)
    ENDIF

    ALLOCATE (zzp(NFLEVG,NSPEC2))

    IF (LJB_NONLINEAR_BALANCE) THEN
      CALL BALNONLIN(SPVOR,ZZP)
    ELSE
      CALL BALSTAT  (NFLEVL,NSMAX,NASM0,NSPEC2,SPVOR,SPDIV,ZZP,BFACT1,BFACT2)
    ENDIF
    CALL BALVERTI (ZZP)

    DEALLOCATE (zzp)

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

        CALL DIR_TRANS (PGP=ZGPRH(:,:,:,3), PSPSCALAR=SPQ, KPROMA=NPROMA, KVSETSC=NBSETLEV)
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
        CALL DIR_TRANS (PGP=ZGPRH(:,:,:,3), PSPSCALAR=ZSPQ, KPROMA=NPROMA, KVSETSC=NBSETLEV)
        ZSP3MEM(:,:,2+NFTHER+YQ%MPSPJB,3-ifl) = ZSPQ
        DEALLOCATE (ZSPQ)
      ENDIF

      irh = 3-irh
    ENDIF

!   interpolate onto Jb vertical levels

    IF (L_JBVCOORD) CALL STEPO ('0AA00NAA0')

!   save current background state

    IF (jmember<N_BGMEMBERS) THEN
      IF (LJBWFDMEM) ifl = jmember + (N_BGMEMBERS-1)*(jdate-1)

      ZSP3MEM(:,:,:,ifl)     = SPA3(:,:,:)
      ZSP2MEM(:,1:NFD2D,ifl) = SPA2(:,1:NFD2D)
    ENDIF

!   calculate difference from previous state, 
!   and update mean difference using the running-mean formula

    IF (.NOT.LJBWFDMEM) ifl = 3-ifl

    IF (jmember>1) THEN
      inavg = jmember-1  + (N_BGMEMBERS-1)*(jdate-1)

      IF (LJBWFDMEM) ifl = inavg

      ZSP3MEM(:,:,:,ifl) = SPA3(:,:,:) - ZSP3MEM(:,:,:,ifl)
      ZSP2MEM(:,1:NFD2D,ifl)   = SPA2(:,1:NFD2D)   - ZSP2MEM(:,1:NFD2D,ifl)

      ZSPAVG3(:,:,:) = ZSPAVG3(:,:,:) + (ZSP3MEM(:,:,:,ifl)-ZSPAVG3(:,:,:))/REAL(inavg,JPRB)
      ZSPAVG2  (:,:) = ZSPAVG2  (:,:) + (ZSP2MEM(:,:,ifl)  -ZSPAVG2(:,:)  )/REAL(inavg,JPRB)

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

  ALLOCATE (ZSP3MEM(NFLEVL,NSPEC2,NS3D,1))
  ALLOCATE (ZSP2MEM(NSPEC2,NS2D,1))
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
    CALL READTMP (j,ifl)
  ENDIF

  ZSP3MEM(:,:,:,ifl) = ZSP3MEM(:,:,:,ifl) - ZSPAVG3(:,:,:)
  ZSP2MEM(:,1:NFD2D,ifl) = ZSP2MEM(:,1:NFD2D,ifl) - ZSPAVG2(:,1:NFD2D)

  IF (.NOT.LJBWFDMEM) THEN
    CALL WRITETMP (j,ifl)
  ENDIF

  SPA3(:,:,:)     = ZSP3MEM(:,:,:,ifl)
  SPA2(:,1:NFD2D) = ZSP2MEM(:,1:NFD2D,ifl)
  CALL STEPO    ('0AA00S000')
ENDDO

DEALLOCATE (ZSPAVG3)
DEALLOCATE (ZSPAVG2)

zndiffs=1.0_JPRB/REAL(INFCDIFFS-1,JPRB)
CALL SCALEFE (zndiffs)
CALL SQRTFE

!       Calculate the horizontal correlations and vertical covariances

WRITE (NULOUT,*) 'Calculate Horizontal and Vertical Correlations'

ALLOCATE (ZFGSCNM(1+5*NFLEVG,0:NSMAX))
ZFGSCNM(:,:) = 0.0_JPRB
CALL SUALLT

DO j=1,INFCDIFFS
  IF (LJBWFDMEM) THEN
    ifl = j
  ELSE
    ifl = 1
    CALL READTMP (j,ifl)
  ENDIF

  SPA3(:,:,:)     = ZSP3MEM(:,:,:,ifl)
  SPA2(:,1:NFD2D) = ZSP2MEM(:,1:NFD2D,ifl)

!   normalize background difference by background error standard deviation

  CALL STEPOTL ('0AA00GAG0')

!   accumulate the power spectrum

  ALLOCATE (ZGSPA3(NFLEVG,NSPEC2G,NS3D))
  ALLOCATE (ZGSPA2(NSPEC2G,NS2D))

  IF (NPROC > 1) THEN
    IF(LTOVSCV) THEN
      ALLOCATE(ZGTOVSCV(NVATOVLENG,NVATOVV))
    ELSE
      ALLOCATE(ZGTOVSCV(0,0))
    ENDIF

    CALL GATHERSPA (ZGSPA3,ZGSPA2,ZGTOVSCV)

    DEALLOCATE(ZGTOVSCV)
  ELSE
    ZGSPA3(:,:,:)     = SPA3(:,:,:)
    ZGSPA2(:,1:NFD2D) = SPA2(:,1:NFD2D)
  ENDIF

  inf3d=0
  DO jfie=1,NVA3D
    inf3d=inf3d+1
    DO jlev=1,NFLEVG
      ifl=jlev+(inf3d-1)*NFLEVG
      inm=0
      DO jn=0,NSMAX
        DO jm=-jn,jn
          inm=inm+1
          ZFGSCNM(ifl,jn) = ZFGSCNM(ifl,jn)&
           & + (1.0_JPRB+REAL(MIN(1,ABS(jm)),JPRB) )&
           & *(ZGSPA3(jlev,NSPINDXG(inm),jfie)**2)  
        ENDDO
      ENDDO
    ENDDO
  ENDDO

  IF (inf3d > 5) CALL ABOR1 ('sujbwavgen inf3d>5')

  DO jfie=1,NFD2D
    ifl=1 + inf3d*NFLEVG
    inm=0
    DO jn=0,NSMAX
      DO jm=-jn,jn
        inm=inm+1
        ZFGSCNM(ifl,jn) = ZFGSCNM(ifl,jn)&
         & + (1.0_JPRB+REAL(MIN(1,ABS(jm)),JPRB) )&
         & *(ZGSPA2(NSPINDXG(inm),jfie)**2)  
      ENDDO
    ENDDO
  ENDDO

  DEALLOCATE (ZGSPA3)
  DEALLOCATE (ZGSPA2)

!   calculate the vertical covariance matrices 

  ALLOCATE (ZSPA3(NFLEVG,NSPEC2,NS3D))
  ALLOCATE (ZSPA2(NSPEC2,NS2D))

  ZSPA3(:,:,:)     = SPA3(:,:,:)
  ZSPA2(:,1:NFD2D) = SPA2(:,1:NFD2D)

  DO JSCALE=1,N_WAVELET_SCALES+1
    SPA3(:,:,:)     = ZSPA3(:,:,:)
    SPA2(:,1:NFD2D) = ZSPA2(:,1:NFD2D)
    CALL WAVXFORM (JSCALE,SPA3,SPA2)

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

    SPA3(:,:,:)     = SPA3(:,:,:)     * zpole
    SPA2(:,1:NFD2D) = SPA2(:,1:NFD2D) * zpole

    IF (VCORVO(JSCALE)%NPTOTG == 1) THEN
      CALL SUJBWAVVC_SP (JSCALE)
    ELSE
      IGPTOT = GRID_DEFINITION(JSCALE)%NGPTOT
      IMAXFLDS = NFLEVG*NVA3D+NVA2D
      INGPBLKS = (IGPTOT+NPROMA-1)/NPROMA

      ALLOCATE (ZGP(NPROMA,IMAXFLDS,INGPBLKS))

      CALL TRANSINV_WAVELET (JSCALE, ZGP, SPA3, SPA2)
      CALL GP_OFFSETS (IVOR, IDIV, IT, IQ, IO3, ISP)

      DO JKGLO=1,IGPTOT,NPROMA
        ICEND=MIN(NPROMA,IGPTOT-JKGLO+1)
        IBL=(JKGLO-1)/NPROMA+1
        IOFF=JKGLO

        CALL SUJBWAVVC (JSCALE,ICEND, &
         & GRID_DEFINITION(JSCALE)%GELAM(IOFF:),&
         & GRID_DEFINITION(JSCALE)%GELAT(IOFF:),&
         & ZGP(1,IVOR,IBL) ,ZGP(1,IDIV,IBL),&
         & ZGP(1,IT,IBL)   ,ZGP(1,IQ,IBL),&
         & ZGP(1,IO3,IBL),&
         & ZGP(1,ISP,IBL))
      ENDDO

      DEALLOCATE (ZGP)
    ENDIF

    CALL MPL_BARRIER (CDSTRING='SUJBWAVGEN')

  ENDDO

  DEALLOCATE (ZSPA3)
  DEALLOCATE (ZSPA2)
ENDDO

CALL SUUNLT

!      Normalize to get the correlation power spectrum

DO j=1,1+inf3d*NFLEVG
  zpole = 0._JPRB
  DO jn=0,NSMAX
    zpole = zpole + ZFGSCNM(j,jn)
  ENDDO
  ZFGSCNM(j,:) = ZFGSCNM(j,:) / zpole
ENDDO

!       Calculate the global mean variance

CALL SUPRFFCE

FCEMN%VO(:) = FCEIMN(NFCEBVO+1:NFCEBVO+NFLEVG)
FCEMN%D (:) = FCEIMN(NFCEBD +1:NFCEBD +NFLEVG)
FCEMN%TU(:) = FCEIMN(NFCEBTU+1:NFCEBTU+NFLEVG)
FCEMN%Q (:) = FCEIMN(NFCEBQ +1:NFCEBQ +NFLEVG)
IF (YO3%LSPJB) FCEMN%O3(:) = FCEIMN(NFCEBO3+1:NFCEBO3+NFLEVG)
FCEMN%PSU   = FCEIMN(NFCEBSPU+1)

!       Calculate the covariance power spectrum as the product of the
!       correlation power spectrum and the global mean variance

ALLOCATE (ZPSPEC(1+5*NFLEVG,0:NSMAX))

DO jlev=1,NFLEVG
  ZPSPEC(jlev         ,:) = ZFGSCNM(jlev         ,:) * FCEMN%VO(jlev)**2
  ZPSPEC(jlev+  NFLEVG,:) = ZFGSCNM(jlev+  NFLEVG,:) * FCEMN%D (jlev)**2
  ZPSPEC(jlev+2*NFLEVG,:) = ZFGSCNM(jlev+2*NFLEVG,:) * FCEMN%TU(jlev)**2
  ZPSPEC(jlev+3*NFLEVG,:) = ZFGSCNM(jlev+3*NFLEVG,:) * FCEMN%Q (jlev)**2
  IF (YO3%LSPJB) &
   & ZPSPEC(jlev+4*NFLEVG,:)= ZFGSCNM(jlev+4*NFLEVG,:)*FCEMN%O3(jlev)**2  
ENDDO

ZPSPEC(1+inf3d*NFLEVG,:) = ZFGSCNM(1+inf3d*NFLEVG,:) * FCEMN%PSU**2

!       Convert the correlation power spectrum to a modal spectrum,
!       and take the inverse square root - as required by JGHCOR.

DO j=1,1+inf3d*NFLEVG
  DO jn=0,NSMAX
    ZFGSCNM(j,jn) = SQRT( REAL(2*jn+1,JPRB) / ZFGSCNM(j,jn) )
  ENDDO
ENDDO

!       Copy ZFGSCNM to their proper places in FGSCNM

DO jlev=1,NFLEVG
  FGSCNM%VOR(jlev,:) = ZFGSCNM(jlev         ,:)
  FGSCNM%DIV(jlev,:) = ZFGSCNM(jlev+  NFLEVG,:)
  FGSCNM%TU (jlev,:) = ZFGSCNM(jlev+2*NFLEVG,:)
  FGSCNM%Q  (jlev,:) = ZFGSCNM(jlev+3*NFLEVG,:)
  IF (YO3%LSPJB) FGSCNM%O3(jlev,:) = ZFGSCNM(jlev+4*NFLEVG,:)
ENDDO

FGSCNM%PSU(:) = ZFGSCNM(1+inf3d*NFLEVG,:)

DEALLOCATE (ZFGSCNM)

!       Deallocate memory for input vectors

DEALLOCATE (ZSP3MEM)
DEALLOCATE (ZSP2MEM)

IF (ALLOCATED(BLTOP)) DEALLOCATE (BLTOP)

!       Covariance matrices have been calculated on each PE from the
!       grid columns owned by the PE. Merge the matrices to get the
!       covariance calculated from all contributing grid points.

DO JSCALE=1,N_WAVELET_SCALES+1
  CALL MERGE_VCOR (VCORVO  (JSCALE))
  CALL MERGE_VCOR (VCORTPS (JSCALE))
  CALL MERGE_VCOR (VCORD   (JSCALE))
  CALL MERGE_VCOR (VCORQ   (JSCALE))
  IF (YO3%LSPJB) CALL MERGE_VCOR (VCORO3 (JSCALE))
ENDDO

!       Calculate the eigenvalues and eigenvectors of the matrices

DO JSCALE=1,N_WAVELET_SCALES+1
  CALL EIGENDECOMPOSE_VCOR (VCORVO (JSCALE))
  CALL EIGENDECOMPOSE_VCOR (VCORTPS(JSCALE))
  CALL EIGENDECOMPOSE_VCOR (VCORD  (JSCALE))
  CALL EIGENDECOMPOSE_VCOR (VCORQ  (JSCALE))
  IF (YO3%LSPJB) CALL EIGENDECOMPOSE_VCOR (VCORO3(JSCALE))
ENDDO

!       Write out the background error statistics

CALL SUJBWAVWRI (ZPSPEC)

DEALLOCATE (ZPSPEC)

IF (LHOOK) CALL DR_HOOK('SUJBWAVGEN',1,ZHOOK_HANDLE)

CONTAINS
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
      CALL ABOR1 ('SAMPLE SIZE TOO SMALL. SINGULAR COVARIANCE MATRIX')
    ENDIF

    ZMAT(:,:) = YD_CV%MATS(:,:,JMAT)
    CALL EIGENMD(ZMAT,ZMODES,ZEVALS,YD_CV%NLEVS)

    IF (MINVAL(ZEVALS(:)) <= 0.0_JPRB) THEN
      WRITE (NULOUT,*) 'COVAR. MATRIX NOT POSITIVE DEFINITE'
      WRITE (NULOUT,*) 'SCALE=',JSCALE,' GLOBAL MATRIX NUMBER=',JG, &
       & ' SAMPLE SIZE=',YD_CV%NSAMPS(JMAT), &
       & ' EIGENVALUES=',ZEVALS(:)  
      DO JJ=1,YD_CV%NLEVS
        WRITE (NULOUT,*) YD_CV%MATS(JJ,:,JMAT)
      ENDDO
      CALL ABOR1 ('COVARIANCE MATRIX NOT POSITIVE DEFINITE')
    ENDIF

    YD_CV%MATS(:,:,JMAT)=ZMODES(:,:)
    YD_CV%EVALS(:,JMAT) =ZEVALS(:)
  ENDIF
ENDDO

IF (LHOOK) CALL DR_HOOK('SUJBWAVGEN:EIGENDECOMPOSE_VCOR',1,ZHOOK_HANDLE)

END SUBROUTINE EIGENDECOMPOSE_VCOR

SUBROUTINE WRITETMP (kfl,kslot)

! Write ZSP3MEM(:,:,:,kslot) and ZSP2MEM(:,1:NFD2D,kslot) to temporary files

USE YOMGRB, ONLY: NGRBVO, NGRBD, NGRBT, NGRBQ, NGRBO3, NGRBLNSP
USE SPECTRAL_FIELDS, ONLY : SPECTRAL_FIELD, ALLOCATE_SPEC, DEALLOCATE_SPEC

INTEGER(KIND=JPIM), INTENT(IN) ::kfl,kslot

INTEGER(KIND=JPIM) :: igribsp(MAX(6,NS3D+NFD2D))
REAL(KIND=JPRB)    :: ZSP1D(NFLEVL,0)

TYPE(SPECTRAL_FIELD) :: YL_SPEC

CHARACTER (LEN = 16) ::  CLTMPFILE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('SUJBWAVGEN:WRITETMP',0,ZHOOK_HANDLE)

igribsp(:)=0
igribsp(1)=NGRBVO
igribsp(2)=NGRBD
igribsp(3)=NGRBT
igribsp(4)=NGRBQ
igribsp(5)=NGRBO3
igribsp(6)=NGRBLNSP

CLTMPFILE = 'sujbwavgen_DNNN_'
WRITE (CLTMPFILE(13:15),'(I3.3)') kfl

CALL ALLOCATE_SPEC (YL_SPEC,NSMAX,NSMAX,NS3D,NFD2D,0,igribsp)
CALl COPY_SPA2SPEC (NS3D,NFD2D,0,ZSP3MEM(:,:,:,kslot),ZSP2MEM(:,1:NFD2D,kslot),ZSP1D,YL_SPEC)
CALL WRITE_SPEC (CLTMPFILE, YL_SPEC, .TRUE., LDGRIB=.false.)
CALL DEALLOCATE_SPEC(YL_SPEC)

IF (LHOOK) CALL DR_HOOK('SUJBWAVGEN:WRITETMP',1,ZHOOK_HANDLE)

END SUBROUTINE WRITETMP

SUBROUTINE READTMP (kfl,kslot)

! Read ZSP3MEM(:,:,:,kslot) and ZSP2MEM(:,1:NFD2D,kslot) from temporary files

USE YOMGRB, ONLY: NGRBVO, NGRBD, NGRBT, NGRBQ, NGRBO3, NGRBLNSP
USE SPECTRAL_FIELDS, ONLY : SPECTRAL_FIELD, ALLOCATE_SPEC, DEALLOCATE_SPEC

INTEGER(KIND=JPIM), INTENT(IN) :: kfl,kslot

INTEGER(KIND=JPIM) :: igribsp(MAX(6,NS3D+NFD2D))
REAL(KIND=JPRB)    :: ZSP1D(NFLEVL,0)

TYPE(SPECTRAL_FIELD) :: YL_SPEC

CHARACTER (LEN = 16) ::  CLTMPFILE
INTEGER(KIND=JPIM) :: ISTEP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('SUJBWAVGEN:READTMP',0,ZHOOK_HANDLE)

igribsp(:)=0
igribsp(1)=NGRBVO
igribsp(2)=NGRBD
igribsp(3)=NGRBT
igribsp(4)=NGRBQ
igribsp(5)=NGRBO3
igribsp(6)=NGRBLNSP

CLTMPFILE = 'sujbwavgen_DNNN_'
WRITE (CLTMPFILE(13:15),'(I3.3)') kfl

CALL ALLOCATE_SPEC (YL_SPEC,NSMAX,NSMAX,NS3D,NFD2D,0,igribsp)
ISTEP=1
CALL READ_SPEC (CLTMPFILE, YL_SPEC, ISTEP, LDGRIB=.false.)
CALl COPY_SPEC2SPA (NS3D,NFD2D,0,YL_SPEC,ZSP3MEM(:,:,:,kslot),ZSP2MEM(:,1:NFD2D,kslot),ZSP1D)
CALL DEALLOCATE_SPEC(YL_SPEC)

IF (LHOOK) CALL DR_HOOK('SUJBWAVGEN:READTMP',1,ZHOOK_HANDLE)
END SUBROUTINE READTMP

SUBROUTINE CALC_GPRH (PGPRH)

USE YOMGEM, ONLY: VBH, VAH

REAL(KIND=JPRB), INTENT(OUT) :: PGPRH(NPROMA,NFLEVG,(NGPTOT+NPROMA-1)/NPROMA)

REAL(KIND=JPRB) :: ZPRSH(NPROMA,0:NFLEVG), ZPRSF(NPROMA,NFLEVG), ZES(NPROMA,NFLEVG)
INTEGER(KIND=JPIM) :: IST
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('SUJBWAVGEN:CALC_GPRH',0,ZHOOK_HANDLE)

IMAXFLDS = NFLEVG*NVA3D+NVA2D
ALLOCATE (ZGP(NPROMA,IMAXFLDS,(NGPTOT+NPROMA-1)/NPROMA))

CALL TRANSINV_WAVELET (0, ZGP, SPA3, SPA2)
CALL GP_OFFSETS (IVOR, IDIV, IT, IQ, IO3, ISP)

DO JKGLO=1,NGPTOT,NPROMA
  IST=1
  ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
  IBL=(JKGLO-1)/NPROMA+1

!              PS
  DO JROF=1,ICEND
    ZPRSH(JROF,NFLEVG)= EXP(ZGP(JROF,ISP,IBL))
  ENDDO

!              P(ETA)
  CALL GPPRE(NPROMA,IST,ICEND,NFLEVG,VAH,VBH,ZPRSH,ZPRSF)

!              RH
  CALL QNEGLIM (ZGP(1,IQ,IBL),1,NPROMA,1,NFLEVG,IST,ICEND,1,NFLEVG)
  CALL GPRH(.FALSE.,NPROMA,IST,ICEND,NFLEVG,1.0_JPRB,0.0_JPRB,&
   & ZGP(1,IQ,IBL), ZGP(1,IT,IBL),ZPRSF,ZES,PGPRH(1,1,IBL))

ENDDO

DEALLOCATE (ZGP)
IF (LHOOK) CALL DR_HOOK('SUJBWAVGEN:CALC_GPRH',1,ZHOOK_HANDLE)
END SUBROUTINE CALC_GPRH

END SUBROUTINE SUJBWAVGEN
