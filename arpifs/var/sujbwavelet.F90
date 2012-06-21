SUBROUTINE SUJBWAVELET

!      SUJBWAVELET - Set up vertical correlation matrices for wavelet Jb

!     Purpose: Set up vertical correlation matrices for wavelet Jb
!     -------

!     Interface: called from SUJBCOV
!     ---------

!     Author: Mike Fisher 98-06-17
!     ------

!     Modifications:
!     -------------
!        D.Dent     : 00-09-01  MPE to MPL conversion
!        M.Fisher   : 00-10-26  Distributed the matrices over PEs
!      R. El Khatib : 01-08-07  Pruning options
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN,     ONLY : NULOUT, NULTMP
USE YOMDIM,     ONLY : NFLEVG, NSMAX
USE YOMCST,     ONLY : RPI
USE YOMMP,      ONLY : MYPROC
USE YOMCT0,     ONLY : NPROC   ,LELAM
USE YOMTAG,     ONLY : MTAGFCE
USE YOMMPI,     ONLY : MREALT
USE YOMLAP,     ONLY : RLAPIN
USE YOMGEM   , ONLY : VP00     ,VAH      ,VBH
USE YOMJG,      ONLY : REDNMC  ,FCEMN    ,FGSCNM  ,LJBENER
USE YOMWAVELET, ONLY : N_WAVELET_SCALES, N_WAVELET_CUTOFFS,&
                     &  WAVELET_FILTERS,  WAVELET_VCOR_STRUCT,&
                     &  LJBWSTATS, VCORVO, VCORTPS, VCORD, VCORQ, VCORO3
USE MPL_MODULE
USE YOM_YGFL , ONLY : YO3


IMPLICIT NONE

INTEGER_M :: JSCALE, INP, INPP1, JN, IORIG, IDATE, ITIME, INBSET,&
        &INSCALES, ICUTOFFS(100), IOMASTER, ITAG, ICUTOFF,&
        &I_WAVELET_SCALES, JJ, ILV950, JL, IL, IPTOTG, ICUT, ILATS, ILEVS

INTEGER_M, ALLOCATABLE :: INLONSG(:)

CHARACTER CLID*10,CLCOM*70,CLFILE*40,CLV*40

REAL_B :: ZSTDEV(1), ZCOR(1,0:NSMAX), ZPRESF(NFLEVG+1), ZPRESH(0:NFLEVG+1), &
        & ZFUDGE

!     -----------------------------------------------------------------

!       Calculate Jb statistics from background or forecast differences

IF (LJBWSTATS) THEN
  CALL SUJBWAVSTATS
ENDIF

!       Open the stats file and check the header

IOMASTER=1
ITAG = MTAGFCE+200

IF (MYPROC==IOMASTER) THEN
  CLFILE='wavelet98.cv'
  WRITE (NULOUT,*) '  Opening input file ',CLFILE
  OPEN  (NULTMP,FILE=clfile,FORM='unformatted')
  READ  (NULTMP) CLID
  WRITE (NULOUT,*) 'GSA ID=',CLID
  IF (CLID/='WAVELET98 ') CALL ABOR1('Bad Jb ID in GSA file')
  READ  (NULTMP) CLCOM
  WRITE (NULOUT,*) ' Description : ',CLCOM
  READ  (NULTMP) IORIG,IDATE,ITIME,INBSET
  WRITE (NULOUT,*) ' Center=',IORIG,' Date=',IDATE,' Time=',ITIME
ENDIF

!       Define/read the wavelet filter bands

IF (MYPROC==IOMASTER) THEN
  READ (NULTMP) INSCALES
  IF (INSCALES > SIZE(ICUTOFFS))&
   &CALL ABOR1 ('Too many wavelet scales in GSA file')

  READ (NULTMP) ICUTOFFS(1:INSCALES)
ENDIF
IF (NPROC>1) THEN
  CALL MPL_BROADCAST(INSCALES,ITAG,    IOMASTER)
  ITAG=ITAG+1
  CALL MPL_BROADCAST(ICUTOFFS(1:INSCALES),ITAG,IOMASTER)
  ITAG=ITAG+1
ENDIF

I_WAVELET_SCALES=INSCALES
DO WHILE (ICUTOFFS(1+INSCALES-I_WAVELET_SCALES) > NSMAX)
  I_WAVELET_SCALES = I_WAVELET_SCALES - 1
ENDDO

IF (I_WAVELET_SCALES /= N_WAVELET_SCALES) THEN
  WRITE (NULOUT,*) I_WAVELET_SCALES, N_WAVELET_SCALES
  CALL ABOR1 ('N_WAVELET_SCALES INCOMPATIBLE WITH GSA FILE')
ENDIF

IF (ANY( N_WAVELET_CUTOFFS(1:N_WAVELET_SCALES)&
 &-ICUTOFFS(1+INSCALES-N_WAVELET_SCALES:INSCALES)&
 &/= 0)) THEN
  WRITE (NULOUT,*) 'FILE HAS CUTOFFS: ',ICUTOFFS(1:INSCALES)
  WRITE (NULOUT,*) 'EXPECTED CUTOFFS: ',&
   &N_WAVELET_CUTOFFS(1:N_WAVELET_SCALES)
  CALL ABOR1 ('N_WAVELET_CUTOFFS INCOMPATIBLE WITH GSA FILE')
ENDIF

!       Define/read the wavelet filters

ALLOCATE (WAVELET_FILTERS(0:NSMAX,N_WAVELET_SCALES))

DO JSCALE=N_WAVELET_SCALES,1,-1
  INP   = N_WAVELET_CUTOFFS(JSCALE)
  INPP1 = N_WAVELET_CUTOFFS(JSCALE+1)
  WAVELET_FILTERS(0:INPP1    ,JSCALE) = 1.0_JPRB
  WAVELET_FILTERS(INP+1:NSMAX,JSCALE) = 0.0_JPRB
  IF (MYPROC==IOMASTER) THEN
    READ (NULTMP) WAVELET_FILTERS(INPP1+1:INP,JSCALE)
  ENDIF
  IF (NPROC>1) THEN
    CALL BROADCREAL (WAVELET_FILTERS(INPP1+1:INP,JSCALE),&
     &INP-INPP1,IOMASTER,ITAG)
    ITAG=ITAG+1
  ENDIF
ENDDO

IF (MYPROC==IOMASTER) THEN
  DO JSCALE=N_WAVELET_SCALES+1,INSCALES
    READ (NULTMP)
  ENDDO
ENDIF

!       Define the multi-resolution spherical transforms

IF (.NOT.LJBWSTATS) CALL SUJBWAVTRANS

!       Read the power spectrum and initialize FCEMN and FGSCNM

CALL READ_POWERSPECTRUM ('VORTICITY',             NFLEVG,FCEMN%VO, FGSCNM%VOR)
CALL READ_POWERSPECTRUM ('UNBALANCED TEMPERATURE',NFLEVG,FCEMN%TU, FGSCNM%TU )
CALL READ_POWERSPECTRUM ('UNBALANCED LNSP',       1,     ZSTDEV,   ZCOR      )
FCEMN%PSU     = ZSTDEV(1)
FGSCNM%PSU(:) = ZCOR(1,:)
CALL READ_POWERSPECTRUM ('UNBALANCED DIVERGENCE', NFLEVG,FCEMN%D,  FGSCNM%DIV)
CALL READ_POWERSPECTRUM ('SPECIFIC HUMIDITY'    , NFLEVG,FCEMN%Q,  FGSCNM%Q  )

IF (YO3%LSP) THEN
  CALL READ_POWERSPECTRUM ('UNBALANCED OZONE',NFLEVG,FCEMN%O3,FGSCNM%O3 )
ELSE IF (MYPROC==IOMASTER) THEN
  READ(NULTMP) CLV
  IF (CLV=='UNBALANCED OZONE') THEN
    READ(NULTMP)
    READ(NULTMP)
  ELSE
    BACKSPACE (NULTMP)
  ENDIF
ENDIF

!       Fix up the spectrum at the truncation-limit

FGSCNM%VOR(:,NSMAX) = FGSCNM%VOR(:,NSMAX-1)**2 /FGSCNM%VOR(:,NSMAX-2)
FGSCNM%DIV(:,NSMAX) = FGSCNM%DIV(:,NSMAX-1)**2 /FGSCNM%DIV(:,NSMAX-2)
FGSCNM%Q  (:,NSMAX) = FGSCNM%Q  (:,NSMAX-1)**2 /FGSCNM%Q  (:,NSMAX-2)
FGSCNM%TU (:,NSMAX) = FGSCNM%TU (:,NSMAX-1)**2 /FGSCNM%TU (:,NSMAX-2)
FGSCNM%PSU  (NSMAX) = FGSCNM%PSU  (NSMAX-1)**2 /FGSCNM%PSU  (NSMAX-2)
IF (YO3%LSP) THEN
  FGSCNM%O3 (:,NSMAX) = FGSCNM%O3 (:,NSMAX-1)**2 /FGSCNM%O3 (:,NSMAX-2)
ENDIF

!       Convert correlation power specta to modal spectra and take inverse
!       square root

DO JN=0,NSMAX
  FGSCNM%VOR(:,JN) = SQRT( (2.0_JPRB * JN + 1.0_JPRB) / FGSCNM%VOR(:,JN) )
  FGSCNM%DIV(:,JN) = SQRT( (2.0_JPRB * JN + 1.0_JPRB) / FGSCNM%DIV(:,JN) )
  FGSCNM%Q  (:,JN) = SQRT( (2.0_JPRB * JN + 1.0_JPRB) / FGSCNM%Q  (:,JN) )
  FGSCNM%TU (:,JN) = SQRT( (2.0_JPRB * JN + 1.0_JPRB) / FGSCNM%TU (:,JN) )
  FGSCNM%PSU(JN)   = SQRT( (2.0_JPRB * JN + 1.0_JPRB) / FGSCNM%PSU(JN)   )
  IF (YO3%LSP) THEN
    FGSCNM%O3 (:,JN) = SQRT( (2.0_JPRB * JN + 1.0_JPRB) / FGSCNM%O3 (:,JN) )
  ENDIF
ENDDO

!       Allocate and read the vertical covariance structures

ALLOCATE (VCORVO (N_WAVELET_SCALES+1))
ALLOCATE (VCORTPS(N_WAVELET_SCALES+1))
ALLOCATE (VCORD  (N_WAVELET_SCALES+1))
ALLOCATE (VCORQ  (N_WAVELET_SCALES+1))
IF (YO3%LSP) ALLOCATE (VCORO3 (N_WAVELET_SCALES+1))

DO JSCALE=N_WAVELET_SCALES+1,1,-1
  ICUTOFF = N_WAVELET_CUTOFFS(JSCALE)
  CALL SUJBWAVALLO (VCORVO (JSCALE),JSCALE,ICUTOFF,NFLEVG  ,&
                  & 'VORTICITY')
  CALL SUJBWAVALLO (VCORTPS(JSCALE),JSCALE,ICUTOFF,NFLEVG+1,&
                  & 'UNBALANCED T AND LNSP')
  CALL SUJBWAVALLO (VCORD  (JSCALE),JSCALE,ICUTOFF,NFLEVG  ,&
                  & 'UNBALANCED DIVERGENCE')
  CALL SUJBWAVALLO (VCORQ  (JSCALE),JSCALE,ICUTOFF,NFLEVG  ,&
                  & 'SPECIFIC HUMIDITY')
  IF (YO3%LSP) THEN
    CALL SUJBWAVALLO (VCORO3(JSCALE),JSCALE,ICUTOFF,NFLEVG,'UNBALANCED OZONE')

  ELSE IF (MYPROC==IOMASTER) THEN
    READ(NULTMP,END=1000) CLV
    IF (CLV=='UNBALANCED OZONE') THEN
!       Skip past the ozone matrices

      READ(NULTMP) ICUT, ILATS, ILEVS
      IF (ILEVS/=NFLEVG .OR. ICUT/=ICUTOFF) THEN
        WRITE (NULOUT,*) 'ILEVS=',ILEVS,' ICUT=',ICUT,' ICUTOFF=',ICUTOFF
        CALL ABOR1 ('sujbwavelet: matrix mismatch')
      ENDIF

      READ(NULTMP)
      ALLOCATE (INLONSG(ILATS))
      READ(NULTMP) INLONSG(:)
      IPTOTG = SUM(INLONSG(:))
      DEALLOCATE (INLONSG)
      READ(NULTMP)

      DO JJ=1,IPTOTG
        READ(NULTMP)
        READ(NULTMP)
      ENDDO
    ELSE
      BACKSPACE (NULTMP)
    ENDIF
1000 CONTINUE
  ENDIF
ENDDO

!       Close the input file

IF (MYPROC==IOMASTER) CLOSE(NULTMP)

!       Calculate symmetric square roots and their inverses from the
!       eigendecompositions

DO JSCALE=1,N_WAVELET_SCALES+1
  CALL SQRT_VCOR (VCORVO (JSCALE))
  CALL SQRT_VCOR (VCORTPS(JSCALE))
  CALL SQRT_VCOR (VCORD  (JSCALE))
  CALL SQRT_VCOR (VCORQ  (JSCALE))
  IF (YO3%LSP) CALL SQRT_VCOR (VCORO3(JSCALE))
ENDDO

!       Estimate profiles of background error standard deviation for those
!       variables which are not used in Jb, but which are nevertheless
!       required for quality control (e.g. total temperature, height, wind).

FCEMN%T(:)  = FCEMN%TU(:) * 2.0_JPRB
FCEMN%PS    = FCEMN%PSU   * 2.0_JPRB

DO JJ=1,NFLEVG
  FCEMN%U(JJ) = 0.0_JPRB
  DO JN=0,NSMAX
    FCEMN%U(JJ)  = FCEMN%U(JJ) -0.5_JPRB * RLAPIN(JN)           &
                       &  * (FCEMN%VO(JJ)**2)                   &
                       &  * (2.0_JPRB * JN + 1.0_JPRB)          &
                       &  / (FGSCNM%VOR(JJ,JN)*FGSCNM%VOR(JJ,JN))
  ENDDO
  FCEMN%U(JJ) = SQRT(FCEMN%U(JJ))
ENDDO

ZPRESH(NFLEVG)=VP00
CALL GPPRE(1,1,1,NFLEVG,VAH,VBH,ZPRESH,ZPRESF)

ILV950=0
DO JL=1,NFLEVG
  IF(ZPRESF(JL)<95000._JPRB) ILV950=JL
ENDDO
IF (ILV950==0) CALL ABOR1 ('CANNOT FIND A LEVEL BELOW 950hP')

WRITE(NULOUT,*) 'height profile is extrapolated below level ',ILV950

DO JJ=1,NFLEVG
  IL=MIN(JJ,ILV950)
!         Do not try to understand this formula
  ZFUDGE=  (1.6_JPRB+REAL(IL,JPRB) / REAL(NFLEVG,JPRB) &
        & *(1.3_JPRB-1.6_JPRB))* 0.00005_JPRB
  FCEMN%Z(JJ) = 0.0_JPRB
  DO JN=0,NSMAX
    FCEMN%Z(JJ) = FCEMN%Z(JJ) + (RLAPIN(JN)**2)            &
                    &          *(ZFUDGE**2)                &
                    &          *(FCEMN%VO(IL)**2)          &
                    &          *(2.0_JPRB * JN + 1.0_JPRB) &
                    &          /(FGSCNM%VOR(IL,JN)*FGSCNM%VOR(IL,JN))
  ENDDO
  FCEMN%Z(JJ) = SQRT(FCEMN%Z(JJ))
ENDDO

!       Scale the background errors by REDNMC

FCEMN%VO(:) = REDNMC*FCEMN%VO(:)
FCEMN%D (:) = REDNMC*FCEMN%D (:)
FCEMN%U (:) = REDNMC*FCEMN%U (:)
FCEMN%Z (:) = REDNMC*FCEMN%Z (:)
FCEMN%T (:) = REDNMC*FCEMN%T (:)
FCEMN%TU(:) = REDNMC*FCEMN%TU(:)
FCEMN%Q (:) = REDNMC*FCEMN%Q (:)
IF(YO3%LSP) FCEMN%O3(:) = REDNMC*FCEMN%O3(:)
FCEMN%PSU    = REDNMC*FCEMN%PSU
FCEMN%PS     = REDNMC*FCEMN%PS

!       Print some diagnostics to the log file

WRITE(NULOUT,*) 'Background error standard deviations have been '//&
               &'multiplied by REDNMC=',REDNMC
WRITE(NULOUT,*) 'Jb preliminary vertical stdev profiles:'
WRITE(NULOUT,*) ' unbal ps : ',FCEMN%PSU*VP00
WRITE(NULOUT,*) ' total ps : ',FCEMN%PS *VP00
IF(YO3%LSP)THEN
  WRITE(NULOUT,*) '       Vor      unbal Div  '//&
   &'    Wind        mass    '//&
   &'     T       unbal T    '//&
   &'     Q       unbal O3'
  DO JJ=1,NFLEVG
    WRITE(NULOUT,'(I3,8(1X,G11.4))') JJ,FCEMN%VO(JJ),&
     &FCEMN%D(JJ),FCEMN%U(JJ) ,FCEMN%Z(JJ),&
     &FCEMN%T(JJ),FCEMN%TU(JJ),FCEMN%Q(JJ),&
     &FCEMN%O3(JJ)
  ENDDO
ELSE
  WRITE(NULOUT,*) '       Vor      unbal Div  '//&
   &'    Wind        mass    '//&
   &'     T       unbal T    '//&
   &'     Q'
  DO JJ=1,NFLEVG
    WRITE(NULOUT,'(I3,8(1X,G11.4))') JJ,FCEMN%VO(JJ),&
     &FCEMN%D(JJ),FCEMN%U(JJ) ,FCEMN%Z(JJ),&
     &FCEMN%T(JJ),FCEMN%TU(JJ),FCEMN%Q(JJ)
  ENDDO
ENDIF

RETURN

CONTAINS

SUBROUTINE SQRT_VCOR (PVC)

!           Calculate the symmetric square root and its inverse from
!           the eigendecomposition

TYPE (WAVELET_VCOR_STRUCT), INTENT(INOUT) :: PVC

REAL_B :: ZMODES(PVC%NLEVS,PVC%NLEVS), ZSQRT
INTEGER_M :: JMAT, JI, JJ, JK

DO JMAT=1,PVC%NPTOT
  ZMODES(:,:) = PVC%MATS(:,:,JMAT)

  PVC%MATS   (:,:,JMAT) = 0.0_JPRB
  PVC%MATINVS(:,:,JMAT) = 0.0_JPRB

  DO JK=1,PVC%NLEVS
    ZSQRT = SQRT(PVC%EVALS(JK,JMAT))
    DO JJ=1,PVC%NLEVS
!OCL NOVREC
      DO JI=1,PVC%NLEVS
        PVC%MATS(JI,JJ,JMAT)    =  PVC%MATS(JI,JJ,JMAT)&
         & + ZMODES(JI,JK)*ZMODES(JJ,JK) / ZSQRT
        PVC%MATINVS(JI,JJ,JMAT) =  PVC%MATINVS(JI,JJ,JMAT)&
         & + ZMODES(JI,JK)*ZMODES(JJ,JK) * ZSQRT
      ENDDO
    ENDDO
  ENDDO
ENDDO

RETURN

END SUBROUTINE SQRT_VCOR

SUBROUTINE READ_POWERSPECTRUM (CDID,KLEVS,PSTDEV,PCOR)

!           Read the powerspectrum, and return the variance and the
!           correlation spectrum

CHARACTER (LEN=*), INTENT(IN)  :: CDID
INTEGER_M        , INTENT(IN)  :: KLEVS
REAL_B           , INTENT(OUT) :: PSTDEV(:),PCOR(:,:)

CHARACTER (LEN=40) :: CLVAR
REAL_B :: ZVAR
REAL_B, ALLOCATABLE :: ZSPEC(:,:)

INTEGER_M :: INMAX, ILEVS, JLEV

IF (MYPROC==IOMASTER) THEN
  READ (NULTMP) CLVAR
  IF (CLVAR/=CDID) THEN
    WRITE (NULOUT,*) 'sujbwavelet: Expected to read ''',&
     &CDID,''', found ''',CLVAR,''''
    CALL ABOR1 ('sujbwavelet: read unexpected variable')
  ENDIF

  READ (NULTMP) INMAX, ILEVS
  IF (INMAX<NSMAX .OR. ILEVS/=KLEVS) THEN
    WRITE (NULOUT,*) 'sujbwavelet: power spectrum stats resolution problem:',&
                   & 'CDID=',CDID
    WRITE (NULOUT,*) 'Spectral resolution: file=',INMAX,' model=',NSMAX
    WRITE (NULOUT,*) 'Vertical resolution: file=',ILEVS,' model=',KLEVS
    CALL ABOR1 ('sujbwavelet: problem reading power spectrum statistics')
  ENDIF
ENDIF

IF (NPROC>1) THEN
  CALL MPL_BROADCAST(INMAX,ITAG,IOMASTER)
  ITAG=ITAG+1
ENDIF

ALLOCATE (ZSPEC(KLEVS,0:INMAX))

IF (MYPROC==IOMASTER) THEN
  READ (NULTMP) ZSPEC
ENDIF

IF (NPROC>1) THEN
  CALL BROADCREAL(ZSPEC,SIZE(ZSPEC),IOMASTER,ITAG)
  ITAG=ITAG+1
ENDIF

DO JLEV=1,KLEVS
  ZVAR = SUM(ZSPEC(JLEV,0:NSMAX))
  PSTDEV(JLEV) = SQRT(ZVAR)
  PCOR(JLEV,0:NSMAX) = ZSPEC(JLEV,0:NSMAX)/ZVAR
ENDDO

DEALLOCATE (ZSPEC)

RETURN
END SUBROUTINE READ_POWERSPECTRUM

END SUBROUTINE SUJBWAVELET
