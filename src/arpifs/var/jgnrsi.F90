SUBROUTINE JGNRSI(YDSPEC)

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
!      W. HECKLEY    *ECMWF*   93-01-06

!     MODIFICATIONS.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMJG    , ONLY : JB_STRUCT ! FCEMN3D, FCEMN2D, SPJB_VARS_INFO, N_SPJB_VARS
USE YOMMP    , ONLY : MYLEVS   ,NPSP
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=), SPECTRAL_FIELD

IMPLICIT NONE
TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSPEC

INTEGER(KIND=JPIM) :: ILV, JLV, JFIELD, IPTJB
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!*    1.    DE-NORMALISATION BY BACKGROUND ERRORS
!           -------------------------------------

IF (LHOOK) CALL DR_HOOK('JGNRSI',0,ZHOOK_HANDLE)

DO JFIELD=1,JB_STRUCT%CONFIG%N_SPJB_VARS
  IPTJB=JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB

  IF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN
    IF (NPSP == 1) THEN
      YDSPEC%SP2D(:,IPTJB) = YDSPEC%SP2D(:,IPTJB)* &
                           & JB_STRUCT%JB_DATA%FCEMN2D(IPTJB)
    ENDIF
  ELSE
    DO JLV=1,YDSPEC%NFLEVL
      ILV=MYLEVS(JLV)
      YDSPEC%SP3D(JLV,:,IPTJB) = YDSPEC%SP3D(JLV,:,IPTJB)* &
                               & JB_STRUCT%JB_DATA%FCEMN3D(ILV,IPTJB)
    ENDDO
  ENDIF
ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('JGNRSI',1,ZHOOK_HANDLE)
END SUBROUTINE JGNRSI
