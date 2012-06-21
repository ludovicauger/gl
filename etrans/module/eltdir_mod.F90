MODULE ELTDIR_MOD
CONTAINS
SUBROUTINE ELTDIR(KM,KMLOC,KF_FS,KF_UV,KF_SCALARS,KLED2,&
 & PSPVOR,PSPDIV,PSPSCALAR,&
 & PSPSC3A,PSPSC3B,PSPSC2 , &
 & KFLDPTRUV,KFLDPTRSC,PSPMEANU,PSPMEANV)


#include "tsmbkind.h"

USE TPM_DIM
USE TPMALD_DIM
USE PRLE2_MOD
USE PREPSNM_MOD
USE EPRFI2_MOD
USE LDFOU2_MOD
USE ELEDIR_MOD
USE ELDSPC2_MOD
USE EUPDSP_MOD  
 
#ifdef DOC

!**** *ELTDIR* - Control of Direct Legendre transform step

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
!		    01-03-14 G. Radnoti aladin version
!	 01-08-27 : R. El Khatib Fix for NPROMATR /= 0
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M, INTENT(IN)  :: KM
INTEGER_M, INTENT(IN)  :: KMLOC
INTEGER_M,INTENT(IN)   :: KF_FS,KF_UV,KF_SCALARS,KLED2

REAL_B  ,OPTIONAL, INTENT(OUT) :: PSPVOR(:,:)
REAL_B  ,OPTIONAL, INTENT(OUT) :: PSPDIV(:,:)
REAL_B  ,OPTIONAL, INTENT(OUT) :: PSPSCALAR(:,:)
REAL_B   ,OPTIONAL,INTENT(OUT) :: PSPSC2(:,:)
REAL_B   ,OPTIONAL,INTENT(OUT) :: PSPSC3A(:,:,:)
REAL_B   ,OPTIONAL,INTENT(OUT) :: PSPSC3B(:,:,:)
INTEGER_M,OPTIONAL,INTENT(IN)  :: KFLDPTRUV(:)
INTEGER_M,OPTIONAL,INTENT(IN)  :: KFLDPTRSC(:)
REAL_B	,OPTIONAL, INTENT(OUT) :: PSPMEANU(:)
REAL_B	,OPTIONAL, INTENT(OUT) :: PSPMEANV(:)


!     LOCAL INTEGER SCALARS
INTEGER_M :: IFC

!     LOCAL REALS
REAL_B :: ZFFT(RALD%NDGLSUR,KLED2), ZVODI(RALD%NDGLSUR,MAX(4*KF_UV,1))

!     ------------------------------------------------------------------

!*	 1.    PREPARE WORK ARRAYS.
!		--------------------
ZFFT=_ZERO_
ZVODI=_ZERO_
CALL EPRFI2(KM,KMLOC,KF_FS,ZFFT)


!     ------------------------------------------------------------------

!*	 2.    DIRECT LEGENDRE TRANSFORM.
!		--------------------------
IFC = 2*KF_FS
CALL ELEDIR(KM,IFC,KLED2,ZFFT)

!     ------------------------------------------------------------------

!*       5.    COMPUTE VORTICITY AND DIVERGENCE.
!              ---------------------------------

IF( KF_UV > 0 ) THEN
  CALL ELDSPC2(KM,KMLOC,KF_UV,KFLDPTRUV,ZFFT,ZVODI,PSPMEANU,PSPMEANV)
ENDIF

!     ------------------------------------------------------------------

!*       6.    UPDATE SPECTRAL ARRAYS.
!              -----------------------
CALL EUPDSP(KM,KF_UV,KF_SCALARS,ZFFT,ZVODI, &
 & PSPVOR,PSPDIV,PSPSCALAR,PSPSC3A,PSPSC3B,PSPSC2 ,KFLDPTRUV,KFLDPTRSC)

!     ------------------------------------------------------------------

END SUBROUTINE ELTDIR
END MODULE ELTDIR_MOD

