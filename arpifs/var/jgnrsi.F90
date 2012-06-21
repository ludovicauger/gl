SUBROUTINE JGNRSI

!**** *JGNRSI*   - DE-NORMALISATION OF
!*                 BACKGROUND ERRORS IN SPECTRAL SPACE

!     PURPOSE.
!     --------

!        DE-NORMALISATION OF
!        BACKGROUND ERRORS IN SPECTRAL SPACE

!**   INTERFACE.
!     ----------

!        *CALL* *JGNRS*

!     METHOD.
!     -------
!         Multiply by sigmas (autoadjoint operator)

!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        W. HECKLEY    *ECMWF*

!     MODIFICATIONS.
!     --------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!        ORIGINAL    93-01-06.
!        F. Bouttier 94-10-10  Split JGNRS->JGNRS/JGNRSI,
!                                     suppress JGNRSAD
!        L. Isaksen  95-06-06  Reordering of spectral arrays
!        Mats Hamrud 95-12-15  Remove NFGM .ne. 1, cleaning
!        L. Isaksen  96-05-05  Adapted for Message Passing
!        M. Fisher   01:08:96 - Normalize vorticity and divergence with
!                               vorticity errors rather than wind errors
!        E. Holm     97-08-20  Ozone included
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVL
USE YOMSPJB  , ONLY : SPVORJB, SPDIVJB, SPTJB, SPQJB, SPO3JB, SPSPJB
USE YOMJG    , ONLY : FCEMN
USE YOMMP    , ONLY : MYLEVS   ,NPSP
USE YOM_YGFL , ONLY : YO3

IMPLICIT NONE

INTEGER(KIND=JPIM) :: ILV, JLV
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!*    1.    DE-NORMALISATION BY BACKGROUND ERRORS
!           -------------------------------------

IF (LHOOK) CALL DR_HOOK('JGNRSI',0,ZHOOK_HANDLE)
DO JLV=1,NFLEVL
  ILV=MYLEVS(JLV)
  SPVORJB(JLV,:) = SPVORJB(JLV,:)*FCEMN%VO(ILV)
  SPDIVJB(JLV,:) = SPDIVJB(JLV,:)*FCEMN%D (ILV)
  SPTJB(JLV,:)   = SPTJB(JLV,:)  *FCEMN%TU(ILV)
  SPQJB(JLV,:)   = SPQJB(JLV,:)  *FCEMN%Q (ILV)
  IF (YO3%LSPJB) SPO3JB(JLV,:) = SPO3JB(JLV,:)*FCEMN%O3(ILV)
ENDDO
IF (NPSP == 1) THEN
  SPSPJB(:) = SPSPJB(:)*FCEMN%PSU
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('JGNRSI',1,ZHOOK_HANDLE)
END SUBROUTINE JGNRSI
