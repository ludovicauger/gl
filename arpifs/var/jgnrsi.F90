SUBROUTINE JGNRSI(YDMP,YDSPEC,YD_JB_STRUCT)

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
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE YOMMP    , ONLY : TMP
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMJG    , ONLY : TYPE_JB_STRUCT
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=), SPECTRAL_FIELD

IMPLICIT NONE
TYPE(TMP)  , INTENT(INOUT) :: YDMP
TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSPEC
TYPE(TYPE_JB_STRUCT), INTENT(IN) :: YD_JB_STRUCT

INTEGER(KIND=JPIM) :: ILV, JLV, JFIELD, IPTJB
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!*    1.    DE-NORMALISATION BY BACKGROUND ERRORS
!           -------------------------------------

IF (LHOOK) CALL DR_HOOK('JGNRSI',0,ZHOOK_HANDLE)
ASSOCIATE(MYLEVS=>YDMP%MYLEVS, NPSP=>YDMP%NPSP)

DO JFIELD=1,YD_JB_STRUCT%CONFIG%N_SPJB_VARS
  IPTJB=YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB

  IF (YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN
    IF (NPSP == 1) THEN
      YDSPEC%SP2D(:,IPTJB) = YDSPEC%SP2D(:,IPTJB)* &
                           & YD_JB_STRUCT%JB_DATA%FCEMN2D(IPTJB)
    ENDIF
  ELSE
    DO JLV=1,YDSPEC%NFLEVL
      ILV=MYLEVS(JLV)
      YDSPEC%SP3D(JLV,:,IPTJB) = YDSPEC%SP3D(JLV,:,IPTJB)* &
                               & YD_JB_STRUCT%JB_DATA%FCEMN3D(ILV,IPTJB)
    ENDDO
  ENDIF
ENDDO

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('JGNRSI',1,ZHOOK_HANDLE)
END SUBROUTINE JGNRSI
