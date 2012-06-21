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

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN,     ONLY : NULOUT
USE YOMLAP,     ONLY : NASM0    ,NSPINDXG 
USE YOMDIMO,    ONLY : NOBTOVG
USE YOMDIM,     ONLY : NFLEVL   ,NFLSUR   ,NSMAX    ,NSPEC2,&
 & NSPEC2G  ,NFLEVG   ,NS3D,&
 & NS2D     ,NPROMA  
USE YOMGEM,     ONLY : NGPTOT
USE YOMSP,      ONLY : SPA3     ,SPA2     ,SPVOR    ,SPDIV,&
 & SPT      ,&
 & SP7A3   ,SP7A2    ,SP7VOR   ,SP7T  
USE YOMJG,      ONLY : BFACT1   ,BFACT2   ,FGSCNM    ,FCEIMN ,NOFCEF   ,&
 & FCEMN, L_JBVCOORD  ,LJB_OMEGA_BALANCE, &
 & LJB_NONLINEAR_BALANCE  
USE YOMCVA,     ONLY : NVA3D    ,NVA2D    ,NVATOVV
USE YOMCT0,     ONLY : NPROC    
USE YOMMPI   , ONLY : MREALT
USE YOMVAR   , ONLY : LTOVSCV
USE YOMFCEB  , ONLY : NFCEBVO  ,NFCEBQ   ,NFCEBTU  ,NFCEBD   ,NFCEBO3  ,&
 & NFCEBSPU ,FCEBUF   ,BLTOP  
USE YOMWAVELET, ONLY : CINFCDF  ,CINREF, N_FCDIFFS, N_DIFFS_PER_REF, &
 & N_WAVELET_SCALES, WAVELET_FILTERS,&
 & VCORVO, VCORD, VCORTPS, VCORQ, VCORO3,&
 & LJBWFDMEM, WAVELET_VCOR_STRUCT  
USE MPL_MODULE
USE YOMGSTATS, ONLY : LSYNCSTATS
USE YOM_YGFL , ONLY : YO3

IMPLICIT NONE

INTEGER(KIND=JPIM) ::      j, jfie, jlev, inm, jn, jm, jscale, ifl, inf3d ,&
 & ipct, jkglo, istc, iendc, i_nrefs  
REAL(KIND=JPRB) ::         zndiffs, zpole, zfilt
REAL(KIND=JPRB) ::         zzp(NFLSUR,NSPEC2),ZGSPA3(NFLEVG,NSPEC2G,NS3D),&
 & ZGSPA2(NSPEC2G,NS2D),ZSPA3(NFLSUR,NSPEC2,NS3D), &
 & ZSPA2(NSPEC2,NS2D),ZSPAVG3(NFLSUR,NSPEC2,NS3D), &
 & ZSPAVG2(NSPEC2,NS2D),ZFGSCNM(1+5*NFLEVG,0:NSMAX), &
 & ZPSPEC(1+5*NFLEVG,0:NSMAX),ZFCE(NPROMA,NOFCEF), &
 & ZDIV(NFLEVL,NSPEC2)  
REAL(KIND=JPRB), ALLOCATABLE :: ZSP3MEM(:,:,:,:),ZSP2MEM(:,:,:),ZGTOVSCV(:,:) ,&
 & ZSP3REF(:,:,:,:),ZSP2REF(:,:,:)  
CHARACTER (LEN = 16) ::  clfile
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTERFACE
#include "readvec.h"
#include "jghcor.h"
#include "sc2rdg.h"
#include "sc2wrg.h"
END INTERFACE

#include "abor1.intfb.h"
#include "balomegatl.intfb.h"
#include "balstat.intfb.h"
#include "balverti.intfb.h"
#include "eigenmd.intfb.h"
#include "gatherspa.intfb.h"
#include "jbvcor_wavelet.intfb.h"
#include "scalefe.intfb.h"
#include "sqrtfe.intfb.h"
#include "stepo.intfb.h"
#include "sujbwavvc_sp.intfb.h"
#include "sujbwavwri.intfb.h"
#include "suprffce.intfb.h"
#include "wavxform.intfb.h"

9990 FORMAT (' ALLOCATED MEMORY FOR FORECAST DIFFERENCES',8(1X,I8))

!       Allocate memory to store the vectors to save on I/O

IF (LHOOK) CALL DR_HOOK('SUJBWAVGEN',0,ZHOOK_HANDLE)
IF (LJBWFDMEM) THEN
  ALLOCATE (ZSP3MEM(NFLSUR,NSPEC2,NS3D,N_FCDIFFS))
  WRITE (NULOUT,9990) SIZE(ZSP3MEM),SHAPE(ZSP3MEM)

  ALLOCATE (ZSP2MEM(NSPEC2,NS2D,N_FCDIFFS))
  WRITE (NULOUT,9990) SIZE(ZSP2MEM),SHAPE(ZSP2MEM)

  IF (L_JBVCOORD) THEN
    I_NREFS=(N_FCDIFFS+N_DIFFS_PER_REF-1)/N_DIFFS_PER_REF

    ALLOCATE (ZSP3REF(NFLSUR,NSPEC2,NS3D,I_NREFS))
    WRITE (NULOUT,9990) SIZE(ZSP3REF),SHAPE(ZSP3REF)

    ALLOCATE (ZSP2REF(NSPEC2,NS2D,I_NREFS))
    WRITE (NULOUT,9990) SIZE(ZSP2REF),SHAPE(ZSP2REF)
  ENDIF
ENDIF

IF (L_JBVCOORD) ALLOCATE (BLTOP(NGPTOT))

IF(LTOVSCV) THEN
  ALLOCATE(ZGTOVSCV(NOBTOVG,NVATOVV))
ELSE
  ALLOCATE(ZGTOVSCV(0,0))
ENDIF

!       Calculate the mean forecast difference

WRITE (NULOUT,*) 'Calculate mean forecast difference'

SPA3(:,:,:)    = 0.0_JPRB
SPA2(:,:)      = 0.0_JPRB
ZSPAVG3(:,:,:) = 0.0_JPRB
ZSPAVG2  (:,:) = 0.0_JPRB

DO j=1,N_FCDIFFS

!   read the reference state and calculate pressure on Jb vertical levels

  IF (L_JBVCOORD) THEN
    IF (MOD(J-1,N_DIFFS_PER_REF)==0) THEN
      clfile = CINREF
      WRITE (clfile(7:9),'(I3.3)') 1+j/N_DIFFS_PER_REF
      CALL READVEC  (clfile,PBLTOP=BLTOP)
      IF (LJBWFDMEM) THEN
        ZSP3REF(:,:,:,1+j/N_DIFFS_PER_REF) = SPA3(:,:,:)
        ZSP2REF(:,:,1+j/N_DIFFS_PER_REF)   = SPA2(:,:)
      ENDIF
      SP7A3(:,:,:) = SPA3(:,:,:)
      SP7A2(:,:)   = SPA2(:,:)
      CALL STEPO('0IB00H000')
    ENDIF
  ENDIF

!   read the forecast difference

  clfile = CINFCDF
  WRITE (clfile(7:9),'(I3.3)') j
  CALL READVEC  (clfile)

  IF (LJBWFDMEM) THEN
    ZSP3MEM(:,:,:,j) = SPA3(:,:,:)
    ZSP2MEM(:,:,j)   = SPA2(:,:)
  ENDIF

!   apply the balance operator

  IF (LJB_OMEGA_BALANCE) THEN
    CALL ABOR1 ('this won''t work: SP7VOR and SP7T are not defined...')
    CALL BALOMEGATL (SPVOR,SPT,SP7VOR,SP7T,ZDIV)
    SPDIV(:,:) = SPDIV(:,:) - ZDIV(:,:)
  ENDIF
  IF (LJB_NONLINEAR_BALANCE) THEN
    CALL ABOR1 ('this won''t work: SP7VOR and SP7T are not defined...')
!    CALL BALNONLIN(SPVOR,SP7VOR,ZZP)
  ELSE
    CALL BALSTAT  (NFLEVL,NSMAX,NASM0,NSPEC2,SPVOR,SPDIV,ZZP,BFACT1,BFACT2)
  ENDIF
  CALL BALVERTI (ZZP)

!   interpolate onto Jb vertical levels

  IF (L_JBVCOORD) CALL STEPO ('0AA00NAA0')

!   running-mean formula

  ZSPAVG3(:,:,:) = ZSPAVG3(:,:,:) + (SPA3(:,:,:)-ZSPAVG3(:,:,:))/REAL(j,JPRB)
  ZSPAVG2  (:,:) = ZSPAVG2  (:,:) + (SPA2  (:,:)-ZSPAVG2  (:,:))/REAL(j,JPRB)
ENDDO

!       Calculate the sample standard deviations in grid space

WRITE (NULOUT,*) 'Calculate Sample Gridpoint Standard Deviations'

!       Zero FCEBUF

ipct=1
do jkglo=1,NGPTOT,NPROMA
  istc=1
  iendc=min(NPROMA,NGPTOT-jkglo+1)
  zfce(:,:)=0.0_JPRB
  call SC2WRG (FCEBUF,ipct,jkglo,istc,iendc,zfce)
enddo

!       Accumulate the sum of squares of departures from the mean

DO j=1,N_FCDIFFS
  IF (L_JBVCOORD) THEN
    IF (MOD(J-1,N_DIFFS_PER_REF)==0) THEN
      IF (LJBWFDMEM) THEN
        SP7A3(:,:,:) = ZSP3REF(:,:,:,1+j/N_DIFFS_PER_REF)
        SP7A2(:,:)   = ZSP2REF(:,:,  1+j/N_DIFFS_PER_REF)
      ELSE
        clfile = CINREF
        WRITE (clfile(7:9),'(I3.3)') 1+j/N_DIFFS_PER_REF
        CALL READVEC  (clfile,PBLTOP=BLTOP)
        SP7A3(:,:,:) = SPA3(:,:,:)
        SP7A2(:,:)   = SPA2(:,:)
      ENDIF
      CALL STEPO('0IB00H000')
    ENDIF
  ENDIF
  IF (LJBWFDMEM) THEN
    SPA3(:,:,:) = ZSP3MEM(:,:,:,j)
    SPA2(:,:)   = ZSP2MEM(:,:,j)
  ELSE
    clfile = CINFCDF
    WRITE (clfile(7:9),'(I3.3)') j
    CALL READVEC  (clfile)
  ENDIF
  CALL BALSTAT  (NFLEVL,NSMAX,NASM0,NSPEC2,SPVOR,SPDIV,ZZP,BFACT1,BFACT2)
  CALL BALVERTI (ZZP)

!   interpolate onto Jb vertical levels

  IF (L_JBVCOORD) CALL STEPO ('0AA00NAA0')

!   subtract the mean

  SPA3(:,:,:)    = SPA3(:,:,:) - ZSPAVG3(:,:,:)
  SPA2(:,:)      = SPA2(:,:)   - ZSPAVG2  (:,:)

!   accumulate

  CALL STEPO    ('0AA00S000')
ENDDO

!       Scale by 1/N_FCDIFFS and take the square root

zndiffs=1.0_JPRB/N_FCDIFFS
CALL SCALEFE (zndiffs)
CALL SQRTFE

!       Calculate the horizontal correlations and vertical covariances

WRITE (NULOUT,*) 'Calculate Horizontal and Vertical Correlations'

ZFGSCNM(:,:) = 0.0_JPRB

DO j=1,N_FCDIFFS

!   read a reference state

  IF (L_JBVCOORD) THEN
    IF (MOD(J-1,N_DIFFS_PER_REF)==0) THEN
      IF (LJBWFDMEM) THEN
        SP7A3(:,:,:) = ZSP3REF(:,:,:,1+j/N_DIFFS_PER_REF)
        SP7A2(:,:)   = ZSP2REF(:,:,  1+j/N_DIFFS_PER_REF)
      ELSE
        clfile = CINREF
        WRITE (clfile(7:9),'(I3.3)') 1+j/N_DIFFS_PER_REF
        CALL READVEC  (clfile,PBLTOP=BLTOP)
        SP7A3(:,:,:) = SPA3(:,:,:)
        SP7A2(:,:)   = SPA2(:,:)
      ENDIF
      CALL STEPO('0IB00H000')
    ENDIF
  ENDIF

!   read a forecast difference

  IF (LJBWFDMEM) THEN
    SPA3(:,:,:) = ZSP3MEM(:,:,:,j)
    SPA2(:,:)   = ZSP2MEM(:,:,j)
  ELSE
    clfile = CINFCDF
    WRITE (clfile(7:9),'(I3.3)') j
    CALL READVEC  (clfile)
  ENDIF

  CALL BALSTAT  (NFLEVL,NSMAX,NASM0,NSPEC2,SPVOR,SPDIV,ZZP,BFACT1,BFACT2)
  CALL BALVERTI (ZZP)

!   interpolate onto Jb vertical levels

  IF (L_JBVCOORD) CALL STEPO ('0AA00NAA0')

  SPA3(:,:,:)    = SPA3(:,:,:) - ZSPAVG3(:,:,:)
  SPA2(:,:)      = SPA2(:,:)   - ZSPAVG2  (:,:)

!   normalize by background error

  CALL STEPO('0AA00GAG0')

!   accumulate the power spectrum

  IF (NPROC > 1) THEN
    CALL GATHERSPA (ZGSPA3,ZGSPA2,ZGTOVSCV)
    IF (ALLOCATED(ZGTOVSCV)) DEALLOCATE(ZGTOVSCV)
  ELSE
    ZGSPA3(:,:,:) = SPA3(:,:,:)
    ZGSPA2(:,:)   = SPA2(:,:)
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

  DO jfie=1,NVA2D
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

!   calculate the vertical covariance matrices 

  ZSPA3(:,:,:) = SPA3(:,:,:)
  ZSPA2(:,:)   = SPA2(:,:)

  DO JSCALE=1,N_WAVELET_SCALES+1
    SPA3(:,:,:) = ZSPA3(:,:,:)
    SPA2(:,:)   = ZSPA2(:,:)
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
    SPA3(:,:,:) = SPA3(:,:,:) * zpole
    SPA2(:,:)   = SPA2(:,:)   * zpole

    IF (VCORVO(JSCALE)%NPTOTG == 1) THEN
      CALL SUJBWAVVC_SP (JSCALE)
    ELSE
      CALL JBVCOR_WAVELET ('SUJBWAVVC',JSCALE)
    ENDIF
    IF (.NOT.LSYNCSTATS) CALL GSTATS(722,0)
    CALL MPL_BARRIER (CDSTRING='SUJBWAVGEN:')
    IF (.NOT.LSYNCSTATS) CALL GSTATS(722,1)
  ENDDO
ENDDO

IF (ALLOCATED(ZSP3REF)) DEALLOCATE(ZSP3REF)
IF (ALLOCATED(ZSP2REF)) DEALLOCATE(ZSP2REF)

!      Divide by the number of samples to get the power spectrum

DO j=1,1+inf3d*NFLEVG
  ZFGSCNM(j,:) = ZFGSCNM(j,:)/REAL(N_FCDIFFS,JPRB)
ENDDO

!       Adjust ZFGSCNM to an exact correlation power spectrum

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
IF (YO3%LSP) FCEMN%O3(:) = FCEIMN(NFCEBO3+1:NFCEBO3+NFLEVG)
FCEMN%PSU   = FCEIMN(NFCEBSPU+1)

!       Calculate the covariance power spectrum as the product of the
!       correlation power spectrum and the global mean variance

DO jlev=1,NFLEVG
  ZPSPEC(jlev         ,:) = ZFGSCNM(jlev         ,:) * FCEMN%VO(jlev)**2
  ZPSPEC(jlev+  NFLEVG,:) = ZFGSCNM(jlev+  NFLEVG,:) * FCEMN%D (jlev)**2
  ZPSPEC(jlev+2*NFLEVG,:) = ZFGSCNM(jlev+2*NFLEVG,:) * FCEMN%TU(jlev)**2
  ZPSPEC(jlev+3*NFLEVG,:) = ZFGSCNM(jlev+3*NFLEVG,:) * FCEMN%Q (jlev)**2
  IF (YO3%LSP) &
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
  IF (YO3%LSP) FGSCNM%O3(jlev,:) = ZFGSCNM(jlev+4*NFLEVG,:)
ENDDO

FGSCNM%PSU(:) = ZFGSCNM(1+inf3d*NFLEVG,:)

!       Deallocate memory for input vectors

IF (LJBWFDMEM) THEN
  DEALLOCATE (ZSP3MEM)
  DEALLOCATE (ZSP2MEM)
ENDIF

IF (ALLOCATED(BLTOP)) DEALLOCATE (BLTOP)

!       Covariance matrices have been calculated on each PE from the
!       grid columns owned by the PE. Merge the matrices to get the
!       covariance calculated from all contributing grid points.

DO JSCALE=1,N_WAVELET_SCALES+1
  CALL MERGE_VCOR (VCORVO  (JSCALE))
  CALL MERGE_VCOR (VCORTPS (JSCALE))
  CALL MERGE_VCOR (VCORD   (JSCALE))
  CALL MERGE_VCOR (VCORQ   (JSCALE))
  IF (YO3%LSP) CALL MERGE_VCOR (VCORO3 (JSCALE))
ENDDO

!       Calculate the eigenvalues and eigenvectors of the matrices

DO JSCALE=1,N_WAVELET_SCALES+1
  CALL EIGENDECOMPOSE_VCOR (VCORVO (JSCALE))
  CALL EIGENDECOMPOSE_VCOR (VCORTPS(JSCALE))
  CALL EIGENDECOMPOSE_VCOR (VCORD  (JSCALE))
  CALL EIGENDECOMPOSE_VCOR (VCORQ  (JSCALE))
  IF (YO3%LSP) CALL EIGENDECOMPOSE_VCOR (VCORO3(JSCALE))
ENDDO

!       Write out the background error statistics

CALL SUJBWAVWRI (ZPSPEC)

IF (LHOOK) CALL DR_HOOK('SUJBWAVGEN',1,ZHOOK_HANDLE)
CONTAINS
SUBROUTINE MERGE_VCOR (PVC)

!  MERGE_VCOR - Merges covariance matrices calculated by different PEs.

USE YOMMP,      ONLY : MYPROC, NPRCIDS
USE YOMMPI,     ONLY : MREALT
USE YOMCT0,     ONLY : NPROC
USE YOMTAG,     ONLY : MTAGFCE

TYPE (WAVELET_VCOR_STRUCT), INTENT(INOUT) :: PVC

REAL(KIND=JPRB) :: ZMSG(1+PVC%NLEVS*(PVC%NLEVS+1))
INTEGER(KIND=JPIM) :: J, JPROC, ITAG, IL, INY, INX, JI, JJ
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!        Loop over all matrices.

IF (LHOOK) CALL DR_HOOK('MERGE_VCOR',0,ZHOOK_HANDLE)
DO J=1,PVC%NPTOTG
  IF (PVC%LPELIST(J,MYPROC)) THEN
    IF (PVC%MASTERPE(J)/=MYPROC) THEN
!        Send my contribution to the master.
      ITAG=MTAGFCE+J
      DO JJ=1,PVC%NLEVS
        DO JI=1,PVC%NLEVS
          ZMSG(JI+(JJ-1)*PVC%NLEVS) = PVC%MATS(JI,JJ,PVC%INDEXG2L(J))
        ENDDO
        ZMSG(JJ+PVC%NLEVS*PVC%NLEVS) = PVC%SAMPAV(JJ,PVC%INDEXG2L(J))
      ENDDO
      ZMSG(1+PVC%NLEVS*(PVC%NLEVS+1)) = PVC%NSAMPS(PVC%INDEXG2L(J))
      CALL MPL_SEND (ZMSG(:),KDEST=NPRCIDS(PVC%MASTERPE(J)), &
       & KTAG=ITAG, CDSTRING='SUJBWAVGEN:')  
    ELSE

!        Recieve contributions and update the matrix.
      ITAG=MTAGFCE+J
      DO JPROC=1,NPROC
        IF (JPROC/=MYPROC .AND. PVC%LPELIST(J,JPROC)) THEN
          CALL MPL_RECV (ZMSG(:),KSOURCE=NPRCIDS(JPROC), KTAG=ITAG, &
           & CDSTRING='SUJBWAVGEN:')  
          IL = PVC%INDEXG2L(J)
          INX = PVC%NSAMPS(IL)
          INY = NINT(ZMSG(1+PVC%NLEVS*(PVC%NLEVS+1)))

          DO JJ=1,PVC%NLEVS
            DO JI=1,PVC%NLEVS
              PVC%MATS (JI,JJ,IL) = &
               & ( REAL(INX,JPRB)*PVC%MATS (JI,JJ,IL)       &
               & +REAL(INY,JPRB)*ZMSG(JI+(JJ-1)*PVC%NLEVS) &
               & ) / REAL(INX+INY,JPRB)                     &
               & + (REAL(INX*INY,JPRB)/REAL((INX+INY)*(INX+INY),JPRB)) &
               & *(PVC%SAMPAV(JI,IL) - ZMSG(JI+PVC%NLEVS*PVC%NLEVS)) &
               & *(PVC%SAMPAV(JJ,IL) - ZMSG(JJ+PVC%NLEVS*PVC%NLEVS))  
            ENDDO
          ENDDO

          DO JJ=1,PVC%NLEVS
            PVC%SAMPAV(JJ,IL) = &
             & ( REAL(INX,JPRB)*PVC%SAMPAV(JJ,IL)             &
             & +REAL(INY,JPRB)*ZMSG(JJ+PVC%NLEVS*PVC%NLEVS)  &
             & ) / REAL(INX+INY,JPRB)  
          ENDDO

          PVC%NSAMPS(IL) = INX + INY
        ENDIF
      ENDDO
    ENDIF
  ENDIF
ENDDO

IF (LHOOK) CALL DR_HOOK('MERGE_VCOR',1,ZHOOK_HANDLE)
END SUBROUTINE MERGE_VCOR

SUBROUTINE EIGENDECOMPOSE_VCOR (YD_PVC)

!           Calculate the eigendecomposition of the covariance matrices.
!           Only the master PE for each matrix does this.

USE YOMMP,      ONLY : MYPROC, NPRCIDS

TYPE (WAVELET_VCOR_STRUCT), INTENT(INOUT) :: YD_PVC

INTEGER(KIND=JPIM) :: JMAT, JJ, JG

REAL(KIND=JPRB) :: ZMAT(YD_PVC%NLEVS,YD_PVC%NLEVS),ZMODES(YD_PVC%NLEVS,YD_PVC%NLEVS),&
 & ZEVALS(YD_PVC%NLEVS)  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('EIGENDECOMPOSE_VCOR',0,ZHOOK_HANDLE)
DO JG=1,YD_PVC%NPTOTG
  IF (YD_PVC%MASTERPE(JG)==MYPROC) THEN
    JMAT=YD_PVC%INDEXG2L(JG)

    IF (YD_PVC%NSAMPS(JMAT)<YD_PVC%NLEVS) THEN
      WRITE (NULOUT,*) 'SAMPLE SIZE TOO SMALL. SINGULAR COVARIANCE MATRIX'
      WRITE (NULOUT,*) 'GLOBAL MATRIX NUMBER=',JG, &
       & 'SAMPLE SIZE=',YD_PVC%NSAMPS(JMAT)  
      CALL ABOR1 ('SAMPLE SIZE TOO SMALL. SINGULAR COVARIANCE MATRIX')
    ENDIF

    ZMAT(:,:) = YD_PVC%MATS(:,:,JMAT)
    CALL EIGENMD(ZMAT,ZMODES,ZEVALS,YD_PVC%NLEVS)

    IF (MINVAL(ZEVALS(:)) <= 0.0_JPRB) THEN
      WRITE (NULOUT,*) 'COVAR. MATRIX NOT POSITIVE DEFINITE'
      WRITE (NULOUT,*) 'SCALE=',JSCALE,' GLOBAL MATRIX NUMBER=',JG, &
       & ' SAMPLE SIZE=',YD_PVC%NSAMPS(JMAT), &
       & ' EIGENVALUES=',ZEVALS(:)  
      DO JJ=1,YD_PVC%NLEVS
        WRITE (NULOUT,*) YD_PVC%MATS(JJ,:,JMAT)
      ENDDO
      CALL ABOR1 ('COVARIANCE MATRIX NOT POSITIVE DEFINITE')
    ENDIF

    YD_PVC%MATS(:,:,JMAT)=ZMODES(:,:)
    YD_PVC%EVALS(:,JMAT) =ZEVALS(:)
  ENDIF
ENDDO

IF (LHOOK) CALL DR_HOOK('EIGENDECOMPOSE_VCOR',1,ZHOOK_HANDLE)

END SUBROUTINE EIGENDECOMPOSE_VCOR

END SUBROUTINE SUJBWAVGEN
