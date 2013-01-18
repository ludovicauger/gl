MODULE ELTDIR_MOD
CONTAINS
SUBROUTINE ELTDIR(KF_FS,KF_UV,KF_SCALARS,KLED2,&
 & PSPVOR,PSPDIV,PSPSCALAR,&
 & PSPSC3A,PSPSC3B,PSPSC2 , &
 & KFLDPTRUV,KFLDPTRSC,PSPMEANU,PSPMEANV)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE TPM_DIM
USE TPM_DISTR
USE TPMALD_DIM
USE PRLE2_MOD
USE PREPSNM_MOD
USE EPRFI2_MOD
USE LDFOU2_MOD
USE ELEDIR_MOD
USE ELDSPC2_MOD
USE EUPDSP_MOD  
 
USE EXTPER_MOD

!USE PRLE2_MOD
!USE PREPSNM_MOD
USE EPRFI2_MOD      ,ONLY : EPRFI2
!USE LDFOU2_MOD
USE ELEDIR_MOD      ,ONLY : ELEDIR
USE ELDSPC2_MOD     ,ONLY : ELDSPC2
USE EUPDSP_MOD      ,ONLY : EUPDSP
USE EXTPER_MOD      ,ONLY : EXTPER

!**** *ELTDIR* - Control of Direct y-direction Fourier transform step

!     Purpose.
!     --------
!        Tranform from Fourier space to spectral space, compute
!        vorticity and divergence.

!**   Interface.
!     ----------
!        *CALL* *ELTDIR(...)*

!        Explicit arguments :
!        --------------------  KM     - zonal wavenumber
!                              KMLOC  - local zonal wavenumber

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------
!         PRLE2   - prepares the Legendre polonymials for truncation NTMAX.
!         PREPSNM - prepare REPSNM for wavenumber KM
!         PRFI2   - prepares the Fourier work arrays for model variables.
!         LDFOU2  - computations in Fourier space
!         LEDIR   - direct Legendre transform
!         LDSPC2  - computations in spectral space
!         UPDSP   - updating of spectral arrays (fields)

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-11-24
!        Modified : 91-07-01 Philippe Courtier/Mats Hamrud - Rewrite
!                            for uv formulation
!        Modified 93-03-19 D. Giard - CDCONF='T' for tendencies
!        Modified 93-11-18 M. Hamrud - use only one Fourier buffer
!        Modified 94-04-06 R. El khatib Full-POS implementation
!        M.Hamrud  : 94-11-01 New conf 'G' - vor,div->vor,div
!                             instead of u,v->vor,div
!        MPP Group : 95-10-01 Support for Distributed Memory version
!        K. YESSAD (AUGUST 1996):
!               - Legendre transforms for transmission coefficients.
!        Modified : 04/06/99 D.Salmond : change order of AIA and SIA
!            01-03-14 G. Radnoti aladin version
!     01-08-27 : R. El Khatib Fix for NPROMATR /= 0
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        F. Vana + NEC 28-Apr-2009 MPI-OpenMP fix
!        D. Degrauwe  (Feb 2012): Alternative extension zone (E')
!     ------------------------------------------------------------------
!
IMPLICIT NONE
!
!
INTEGER(KIND=JPIM),INTENT(IN)   :: KF_FS,KF_UV,KF_SCALARS,KLED2

REAL(KIND=JPRB)  ,OPTIONAL, INTENT(OUT) :: PSPVOR(:,:)
REAL(KIND=JPRB)  ,OPTIONAL, INTENT(OUT) :: PSPDIV(:,:)
REAL(KIND=JPRB)  ,OPTIONAL, INTENT(OUT) :: PSPSCALAR(:,:)
REAL(KIND=JPRB)   ,OPTIONAL,INTENT(OUT) :: PSPSC2(:,:)
REAL(KIND=JPRB)   ,OPTIONAL,INTENT(OUT) :: PSPSC3A(:,:,:)
REAL(KIND=JPRB)   ,OPTIONAL,INTENT(OUT) :: PSPSC3B(:,:,:)
INTEGER(KIND=JPIM),OPTIONAL,INTENT(IN)  :: KFLDPTRUV(:)
INTEGER(KIND=JPIM),OPTIONAL,INTENT(IN)  :: KFLDPTRSC(:)
REAL(KIND=JPRB)    ,OPTIONAL, INTENT(OUT) :: PSPMEANU(:)
REAL(KIND=JPRB)    ,OPTIONAL, INTENT(OUT) :: PSPMEANV(:)

INTEGER(KIND=JPIM) :: IFC, INDEX(2*KF_FS), JF, JDIM
INTEGER(KIND=JPIM) :: KM
INTEGER(KIND=JPIM) :: KMLOC

REAL(KIND=JPRB) :: ZFFT(RALD%NDGLSUR+R%NNOEXTZG,KLED2,D%NUMP)
REAL(KIND=JPRB) :: ZVODI(RALD%NDGLSUR+R%NNOEXTZG,MAX(4*KF_UV,1),D%NUMP)
REAL(KIND=JPRB) :: ZFFT2(KLED2,RALD%NDGLSUR+R%NNOEXTZG,D%NUMP)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('ELTDIR_MOD:ELTDIR',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

! pushed loop was inserted and split up into three parts
! the first and third one can be parallelized
! the second part must not be parallelized because it does include communication

!$OMP PARALLEL DO PRIVATE(KMLOC,KM,JF,JDIM,INDEX)
DO KMLOC=1,D%NUMP
  KM = D%MYMS(KMLOC)

!*     1.    PREPARE WORK ARRAYS.
!        --------------------

  ZFFT(:,:,KMLOC)=0.0_JPRB
  ZVODI(:,:,KMLOC)=0.0_JPRB
  CALL EPRFI2(KM,KMLOC,KF_FS,ZFFT(:,:,KMLOC))
  IFC = 2*KF_FS
  IF(RALD%LNOEXTZ) THEN
!    Periodization of fields in "y" direction
    DO JF = 1,IFC
      DO JDIM = RALD%NDGUNG,RALD%NDGUXG
        ZFFT2(JF,JDIM,KMLOC)=ZFFT(JDIM,JF,KMLOC)
      ENDDO
    ENDDO
    INDEX(1)=0
    CALL EXTPER(ZFFT2(:,:,KMLOC),R%NDGL,RALD%NDGUNG,RALD%NDGUXG,IFC,1,INDEX,0)
    DO JF = 1,IFC
      DO JDIM = 1,R%NDGL
        ZFFT(JDIM,JF,KMLOC) = ZFFT2(JF,JDIM,KMLOC)
      ENDDO
    ENDDO
  ENDIF

  IFC = 2*KF_FS
  IF(R%NNOEXTZG>0) THEN
!    Periodization of fields in "y" direction
    DO JF = 1,IFC
      DO JDIM = 1,R%NDGL
        ZFFT2(JF,JDIM,KMLOC)=ZFFT(JDIM,JF,KMLOC)
      ENDDO
    ENDDO
    INDEX(1)=0
    CALL EXTPER(ZFFT2(:,:,KMLOC),R%NDGL+R%NNOEXTZG,1,R%NDGL,IFC,1,INDEX,0)
    DO JF = 1,IFC
      DO JDIM = 1,R%NDGL+R%NNOEXTZG
        ZFFT(JDIM,JF,KMLOC) = ZFFT2(JF,JDIM,KMLOC)
      ENDDO
    ENDDO
  ENDIF

!     ------------------------------------------------------------------

!*     2.    DIRECT LEGENDRE TRANSFORM.
!        --------------------------

  IFC = 2*KF_FS
  CALL ELEDIR(KM,IFC,KLED2,ZFFT(:,:,KMLOC))

END DO
!$OMP END PARALLEL DO

!     ------------------------------------------------------------------

!*       5.    COMPUTE VORTICITY AND DIVERGENCE.
!              ---------------------------------

  IF( KF_UV > 0 ) THEN

DO KMLOC=1,D%NUMP
  KM = D%MYMS(KMLOC)

    CALL ELDSPC2(KM,KMLOC,KF_UV,KFLDPTRUV,ZFFT(:,:,KMLOC), &
 &   ZVODI(:,:,KMLOC),PSPMEANU,PSPMEANV)

END DO

  ENDIF

!     ------------------------------------------------------------------

!*       6.    UPDATE SPECTRAL ARRAYS.
!              -----------------------

!$OMP PARALLEL DO PRIVATE(KMLOC,KM)
DO KMLOC=1,D%NUMP
  KM = D%MYMS(KMLOC)

  CALL EUPDSP(KM,KF_UV,KF_SCALARS,ZFFT(:,:,KMLOC),ZVODI(:,:,KMLOC), &
 & PSPVOR,PSPDIV,PSPSCALAR,PSPSC3A,PSPSC3B,PSPSC2 ,KFLDPTRUV,KFLDPTRSC)

END DO
!$OMP END PARALLEL DO

IF (LHOOK) CALL DR_HOOK('ELTDIR_MOD:ELTDIR',1,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

END SUBROUTINE ELTDIR
END MODULE ELTDIR_MOD
