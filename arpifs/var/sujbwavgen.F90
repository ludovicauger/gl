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
!       M.Hamrud   : 00-02-02  Removal of MYSENDA etc.
!       M.Fisher   : 00-08-22  Removal of call to SUJBCOSU. (It spoils
!                              the vertical matrices for large scales.)
!       D.Dent     : 00-09-01  Convert from MPE to MPL
!       M.Fisher   : 00-10-26  Distributed the matrices over PEs

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN,     ONLY : NULOUT
USE YOMLAP,     ONLY : NASM0    ,MYMS     ,NSPINDXG ,NVALUE
USE YOMDIMO,    ONLY : NOBTOVG
USE YOMDIM,     ONLY : NFLEVL   ,NFLSUR   ,NSMAX    ,NSPEC2,&
                       &LSPO3    ,NSPEC2G  ,NFLEVG   ,NS3D,&
                       &NS2D     ,NUMP     ,NPROMA
USE YOMGEM,     ONLY : NGPTOT    ,NBDYSZ
USE YOMSP,      ONLY : SPA3     ,SPA2     ,SPVOR    ,SPDIV,&
                       &SPT      ,SPQ      ,SPO3     ,SPSP,&
                       &SP7A3   ,SP7A2
USE YOMJG,      ONLY : BFACT1   ,BFACT2   ,FGSCNM    ,FCEIMN ,NOFCEF   ,&
                     & FCEMN, L_JBVCOORD
USE YOMCVA,     ONLY : NVA3D    ,NVA2D    ,NVATOVV
USE YOMCT0,     ONLY : NPROC    ,NPRTRW
USE YOMMPI   , ONLY : MREALT
USE YOMVAR   , ONLY : LTOVSCV
USE YOMFCEB  , ONLY : NFCEBVO  ,NFCEBQ   ,NFCEBTU  ,NFCEBD   ,NFCEBO3  ,&
                    & NFCEBSPU ,FCEBUF   ,BLTOP
USE YOMWAVELET, ONLY : CINFCDF  ,CINREF, N_FCDIFFS, N_DIFFS_PER_REF, &
                       &N_WAVELET_SCALES, WAVELET_FILTERS,&
                       &VCORVO, VCORD, VCORTPS, VCORQ, VCORO3,&
                       &MSCALE, LJBWFDMEM, WAVELET_VCOR_STRUCT
USE MPL_MODULE

IMPLICIT NONE

INTEGER_M ::      j, jfie, jlev, inm, jn, jm, jscale, ifl, ierr, inf3d ,&
             &    ipct, jkglo, istc, iendc, i_nrefs
REAL_B ::         zndiffs, zpole, zfilt
REAL_B ::         zzp(NFLSUR,NSPEC2),ZGSPA3(NFLEVG,NSPEC2G,NS3D),&
             & ZGSPA2(NSPEC2G,NS2D),ZSPA3(NFLSUR,NSPEC2,NS3D), &
             & ZSPA2(NSPEC2,NS2D),ZSPAVG3(NFLSUR,NSPEC2,NS3D), &
             & ZSPAVG2(NSPEC2,NS2D),ZFGSCNM(1+5*NFLEVG,0:NSMAX), &
             & ZPSPEC(1+5*NFLEVG,0:NSMAX),ZFCE(NPROMA,NOFCEF)
REAL_B, ALLOCATABLE :: ZSP3MEM(:,:,:,:),ZSP2MEM(:,:,:),ZTOVSCVX(:,:) ,&
                     & ZSP3REF(:,:,:,:),ZSP2REF(:,:,:)
CHARACTER*16 clfile

INTERFACE
#include "readvec.h"
#include "jghcor.h"
#include "sc2rdg.h"
#include "sc2wrg.h"
END INTERFACE

9990 FORMAT (' ALLOCATED MEMORY FOR FORECAST DIFFERENCES',8(1X,I8))

!       Allocate memory to store the vectors to save on I/O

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

IF (L_JBVCOORD) ALLOCATE (BLTOP(NBDYSZ))

IF(LTOVSCV) THEN
  ALLOCATE(ZTOVSCVX(NOBTOVG,NVATOVV))
ELSE
  ALLOCATE(ZTOVSCVX(0,0))
ENDIF

!       Calculate the mean forecast difference

WRITE (NULOUT,*) 'Calculate mean forecast difference'

SPA3(:,:,:)    = _ZERO_
SPA2(:,:)      = _ZERO_
ZSPAVG3(:,:,:) = _ZERO_
ZSPAVG2  (:,:) = _ZERO_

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

  CALL BALSTAT  (NFLEVL,NSMAX,NASM0,NSPEC2,SPVOR,SPDIV,ZZP,BFACT1,BFACT2)
  CALL BALVERTI (ZZP)

!   interpolate onto Jb vertical levels

  IF (L_JBVCOORD) CALL STEPO ('0AA00NAA0')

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

!       Put -N_FCDIFFS times the square of the mean into FCEBUF

SPA3(:,:,:) = ZSPAVG3(:,:,:)
SPA2  (:,:) = ZSPAVG2  (:,:)
CALL STEPO    ('0AA00S000')

zndiffs = REAL(-N_FCDIFFS,JPRB)
CALL SCALEFE (zndiffs)

!       Next, add in the squares of the gridpoint values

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
  IF (L_JBVCOORD) CALL STEPO ('0AA00NAA0')
  CALL STEPO    ('0AA00S000')
ENDDO

!       Finally, scale by 1/N_FCDIFFS and take the square root

zndiffs=_ONE_/N_FCDIFFS
CALL SCALEFE (zndiffs)
CALL SQRTFE

!       Calculate the horizontal correlations

WRITE (NULOUT,*) 'Calculate Horizontal Correlations'

ZFGSCNM(:,:) = _ZERO_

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

!   normalise by background error

  CALL STEPO('0AA00GAG0')

!   accumulate the power spectrum

  IF (NPROC > 1) THEN
    CALL GATHERSPA (ZGSPA3,ZGSPA2,ZTOVSCVX)
  ELSE
    ZGSPA3(:,:,:) = SPA3(:,:,:)
    ZGSPA2(:,:)   = SPA2(:,:)
  ENDIF

  inf3d=0
  DO jfie=1,NS3D
    IF (NVA3D(jfie) == 1) THEN
      inf3d=inf3d+1
      DO jlev=1,NFLEVG
        ifl=jlev+(inf3d-1)*NFLEVG
        inm=0
        DO jn=0,NSMAX
          DO jm=-jn,jn
            inm=inm+1
            ZFGSCNM(ifl,jn) = ZFGSCNM(ifl,jn)&
             &+ (_ONE_+REAL(MIN(1,ABS(jm)),JPRB) )&
             &*(ZGSPA3(jlev,NSPINDXG(inm),jfie)**2)
          ENDDO
        ENDDO
      ENDDO
    ENDIF
  ENDDO

  IF (inf3d > 5) CALL ABOR1 ('sujbwavgen inf3d>5')

  DO jfie=1,NS2D
    IF (NVA2D(jfie) == 1) THEN
      ifl=1 + inf3d*NFLEVG
      inm=0
      DO jn=0,NSMAX
        DO jm=-jn,jn
          inm=inm+1
          ZFGSCNM(ifl,jn) = ZFGSCNM(ifl,jn)&
           &+ (_ONE_+REAL(MIN(1,ABS(jm)),JPRB) )&
           &*(ZGSPA2(NSPINDXG(inm),jfie)**2)
        ENDDO
      ENDDO
    ENDIF
  ENDDO
ENDDO

!      Divide by the number of samples to get the power spectrum

DO j=1,1+inf3d*NFLEVG
  ZFGSCNM(j,:) = ZFGSCNM(j,:)/REAL(N_FCDIFFS,JPRB)
ENDDO

!      Replace the global means for vorticity and divergence with
!      someting innocuous.

!mfDO jlev=1,NFLEVG
!mf  ZFGSCNM(jlev       ,0) = ZFGSCNM(jlev       ,1)**2 /ZFGSCNM(jlev       ,2)
!mf  ZFGSCNM(jlev+NFLEVG,0) = ZFGSCNM(jlev+NFLEVG,1)**2 /ZFGSCNM(jlev+NFLEVG,2)
!mfENDDO

!       Make sure ZFGSCNM represents a correlation function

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
IF (LSPO3) FCEMN%O3(:) = FCEIMN(NFCEBO3+1:NFCEBO3+NFLEVG)
FCEMN%PSU   = FCEIMN(NFCEBSPU+1)

!       Calculate the covariance power spectrum as the product of the
!       correlation power spectrum and the global mean variance

DO jlev=1,NFLEVG
  ZPSPEC(jlev         ,:) = ZFGSCNM(jlev         ,:) * FCEMN%VO(jlev)**2
  ZPSPEC(jlev+  NFLEVG,:) = ZFGSCNM(jlev+  NFLEVG,:) * FCEMN%D (jlev)**2
  ZPSPEC(jlev+2*NFLEVG,:) = ZFGSCNM(jlev+2*NFLEVG,:) * FCEMN%TU(jlev)**2
  ZPSPEC(jlev+3*NFLEVG,:) = ZFGSCNM(jlev+3*NFLEVG,:) * FCEMN%Q (jlev)**2
  IF (LSPO3) &
   & ZPSPEC(jlev+4*NFLEVG,:)= ZFGSCNM(jlev+4*NFLEVG,:)*FCEMN%O3(jlev)**2
ENDDO

ZPSPEC(1+inf3d*NFLEVG,:) = ZFGSCNM(1+inf3d*NFLEVG,:) * FCEMN%PSU**2

!       Convert to modal spectrum, and take the inverse square root,
!       as required by JGHCOR.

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
  IF (LSPO3) FGSCNM%O3(jlev,:) = ZFGSCNM(jlev+4*NFLEVG,:)
ENDDO

FGSCNM%PSU(:) = ZFGSCNM(1+inf3d*NFLEVG,:)

!       Reconstitute the vertical covariance matrices from their
!       eigendecompositions

DO JSCALE=1,N_WAVELET_SCALES+1
  CALL RECOMPOSE_VCOR (VCORVO (JSCALE))
  CALL RECOMPOSE_VCOR (VCORTPS(JSCALE))
  CALL RECOMPOSE_VCOR (VCORD  (JSCALE))
  CALL RECOMPOSE_VCOR (VCORQ  (JSCALE))
  IF (LSPO3) CALL RECOMPOSE_VCOR (VCORO3(JSCALE))
ENDDO

!       Update the vertical correlations

WRITE (NULOUT,*) 'Calculate/Update Vertical Correlations'

DO j=1,N_FCDIFFS

!   read the reference state and calculate pressure on Jb vertical levels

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

!   read the forecast difference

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

!   normalise by background error and interpolate onto Jb vertical levels

  CALL STEPO('0AA00GAG0')

!   apply the homogeneous horizontal correlation operator

  CALL JGHCOR (.true.,SPVOR,SPDIV,SPT,SPQ,SPO3,SPSP,1,NSPEC2,NVALUE)

!   calculate the vertical correlation matrices 

  ZSPA3(:,:,:) = SPA3(:,:,:)
  ZSPA2(:,:)   = SPA2(:,:)

  DO JSCALE=1,N_WAVELET_SCALES+1
    MSCALE=JSCALE
    SPA3(:,:,:) = ZSPA3(:,:,:)
    SPA2(:,:)   = ZSPA2(:,:)
    CALL WAVXFORM (JSCALE,SPA3,SPA2)

    zpole = 0._JPRB
    DO jn=0,NSMAX
      IF (JSCALE > N_WAVELET_SCALES) THEN
        zfilt = WAVELET_FILTERS(JN,N_WAVELET_SCALES)
      ELSEIF (JSCALE == 1) THEN
        zfilt = _ONE_-WAVELET_FILTERS(JN,JSCALE)
      ELSE
        zfilt = (_ONE_-WAVELET_FILTERS(JN,JSCALE))&
         &*WAVELET_FILTERS(JN,JSCALE-1)
      ENDIF
      zpole = zpole + zfilt*REAL( 2*JN +1, JPRB)
    ENDDO
    zpole = _ONE_/SQRT(zpole)
    SPA3(:,:,:) = SPA3(:,:,:) * zpole
    SPA2(:,:)   = SPA2(:,:)   * zpole

    CALL STEPO ('0AA00R000')
    CALL MPL_BARRIER (CDSTRING='SUJBWAVGEN:')
  ENDDO
ENDDO

!       Deallocate memory for input vectors

IF (LJBWFDMEM) THEN
  DEALLOCATE (ZSP3MEM)
  DEALLOCATE (ZSP2MEM)
ENDIF

IF (ALLOCATED(BLTOP)) DEALLOCATE (BLTOP)

!       Calculate the eigenvalues and eigenvectors of the matrices

DO JSCALE=1,N_WAVELET_SCALES+1
  CALL EIGENDECOMPOSE_VCOR (VCORVO (JSCALE))
  CALL EIGENDECOMPOSE_VCOR (VCORTPS(JSCALE))
  CALL EIGENDECOMPOSE_VCOR (VCORD  (JSCALE))
  CALL EIGENDECOMPOSE_VCOR (VCORQ  (JSCALE))
  IF (LSPO3) CALL EIGENDECOMPOSE_VCOR (VCORO3(JSCALE))
ENDDO

!       Write out the background error statistics

CALL SUJBWAVWRI (ZPSPEC)

!       Only one PE calculates each matrix. Copy each matrix to all PEs
!       which need it. Also deallocate elements of WAVELET_VCOR_STRUCTs
!       which are no longer needed.

DO JSCALE=1,N_WAVELET_SCALES+1
  CALL COPY_VCOR (VCORVO  (JSCALE))
  CALL COPY_VCOR (VCORTPS (JSCALE))
  CALL COPY_VCOR (VCORD   (JSCALE))
  CALL COPY_VCOR (VCORQ   (JSCALE))
  IF (LSPO3) CALL COPY_VCOR (VCORO3 (JSCALE))
ENDDO

RETURN
CONTAINS
SUBROUTINE COPY_VCOR (PVC)

!  COPY_VCOR - Copies each matrix from the calculating PE to any PE which
!              wants it.
!              Also deallocates those parts of the WAVELET_VCOR_STRUCTs
!              which are only required when calculating the matrices.

USE YOMMP,      ONLY : MYPROC, NPRCIDS
USE YOMMPI,     ONLY : MREALT
USE YOMCT0,     ONLY : NPROC
USE YOMTAG,     ONLY : MTAGFCE

TYPE (WAVELET_VCOR_STRUCT), INTENT(INOUT) :: PVC

REAL_B :: ZMSG(PVC%NLEVS,PVC%NLEVS+1)
INTEGER_M :: J, JPROC, ITAG, ITAGR, ISENDER, ILEN

!        Loop over all matrices.
!        If I am the calculating PE for this matrix, send it to all other PEs.
!        Otherwise, receive the matrix from the calculating PE and store it.

DO J=1,PVC%NPTOTG
  IF (PVC%NPELIST(J)==MYPROC) THEN
    ZMSG(:,1:PVC%NLEVS) = PVC%MATS (:,:,PVC%INDEXG2L(J))
    ZMSG(:,PVC%NLEVS+1) = PVC%EVALS(:,PVC%INDEXG2L(J))
    DO JPROC=1,NPROC
      IF (JPROC/=MYPROC) THEN
        ITAG=MTAGFCE+J
        CALL MPL_SEND (ZMSG(:,:),KDEST=NPRCIDS(JPROC), KTAG=ITAG, &
               &       CDSTRING='SUJBWAVGEN:')
      ENDIF
    ENDDO
  ELSE
    ITAG=MTAGFCE+J
    CALL MPL_RECV (ZMSG(:,:),KSOURCE=NPRCIDS(PVC%NPELIST(J)), KTAG=ITAG, &
           &       CDSTRING='SUJBWAVGEN:')
    IF (PVC%INDEXG2L(J)>0 .AND. PVC%INDEXG2L(J)<=PVC%NPTOT) THEN
      PVC%MATS (:,:,PVC%INDEXG2L(J)) = ZMSG(:,1:PVC%NLEVS)
      PVC%EVALS(:,PVC%INDEXG2L(J))   = ZMSG(:,PVC%NLEVS+1)
    ENDIF
  ENDIF
ENDDO

!        Deallocate parts of the structure which are no longer required.

DEALLOCATE (PVC%NPELIST)
DEALLOCATE (PVC%NSAMPS)
DEALLOCATE (PVC%SAMPAV)
DEALLOCATE (PVC%INDEXG2L)

RETURN
END SUBROUTINE COPY_VCOR

SUBROUTINE EIGENDECOMPOSE_VCOR (PVC)

!           Calculate the eigendecomposition of the covariance matrices

USE YOMMP,      ONLY : MYPROC, NPRCIDS

TYPE (WAVELET_VCOR_STRUCT), INTENT(INOUT) :: PVC

INTEGER_M :: JMAT, JJ, JG

REAL_B :: ZMAT(PVC%NLEVS,PVC%NLEVS),ZMODES(PVC%NLEVS,PVC%NLEVS),&
         &ZEVALS(PVC%NLEVS)

DO JG=1,PVC%NPTOTG
  IF (PVC%NPELIST(JG)==MYPROC) THEN
    JMAT=PVC%INDEXG2L(JG)

    IF (PVC%NSAMPS(JMAT)<PVC%NLEVS) THEN
      WRITE (NULOUT,*) 'SAMPLE SIZE TOO SMALL. SINGULAR COVARIANCE MATRIX'
      WRITE (NULOUT,*) 'GLOBAL MATRIX NUMBER=',JG, &
                     & 'SAMPLE SIZE=',PVC%NSAMPS(JMAT)
      CALL ABOR1 ('SAMPLE SIZE TOO SMALL. SINGULAR COVARIANCE MATRIX')
    ENDIF

    ZMAT(:,:) = PVC%MATS(:,:,JMAT)
    CALL EIGENMD(ZMAT,ZMODES,ZEVALS,PVC%NLEVS)

    IF (MINVAL(ZEVALS(:)) <= 0.0_JPRB) THEN
      WRITE (NULOUT,*) 'COVAR. MATRIX NOT POSITIVE DEFINITE'
      WRITE (NULOUT,*) 'GLOBAL MATRIX NUMBER=',JG, &
                     & 'SAMPLE SIZE=',PVC%NSAMPS(JMAT), &
                     & ' EIGENVALUES=',ZEVALS(:)
      DO JJ=1,PVC%NLEVS
        WRITE (NULOUT,*) PVC%MATS(JJ,:,JMAT)
      ENDDO
      CALL ABOR1 ('COVARIANCE MATRIX NOT POSITIVE DEFINITE')
    ENDIF

    PVC%MATS(:,:,JMAT)=ZMODES(:,:)
    PVC%EVALS(:,JMAT) =ZEVALS(:)
  ENDIF
ENDDO

RETURN

END SUBROUTINE EIGENDECOMPOSE_VCOR

SUBROUTINE RECOMPOSE_VCOR (PVC)

!           Reconstitute the covariance matrices from their
!           eigendecompositions

TYPE (WAVELET_VCOR_STRUCT), INTENT(INOUT) :: PVC

REAL_B :: ZMODES(PVC%NLEVS,PVC%NLEVS)
INTEGER_M :: JMAT, JI, JJ, JK

DO JMAT=1,PVC%NPTOT
  ZMODES(:,:) = PVC%MATS(:,:,JMAT)

  PVC%MATS   (:,:,JMAT) = _ZERO_
  PVC%MATINVS(:,:,JMAT) = _ZERO_

  DO JK=1,PVC%NLEVS
    DO JJ=1,PVC%NLEVS
!OCL NOVREC
      DO JI=1,PVC%NLEVS
        PVC%MATS(JI,JJ,JMAT)    =  PVC%MATS(JI,JJ,JMAT)&
         & + ZMODES(JI,JK)*ZMODES(JJ,JK) * PVC%EVALS(JK,JMAT)
      ENDDO
    ENDDO
  ENDDO
ENDDO

RETURN

END SUBROUTINE RECOMPOSE_VCOR

END SUBROUTINE SUJBWAVGEN
