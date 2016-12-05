SUBROUTINE EUVCOPY(YDDIMV,LDREAD,YDSP)

!**** *EUVCOPY*  - read or write mean wind (Aladin complement to RDSPEC/WRSPEC)

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *EUVCOPY

!        Explicit arguments :
!        --------------------
!                  LDREAD : .TRUE. to read mean wind ; .FALSE. to write it.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Ryad El Khatib *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 98-03-30 From STEPO
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        A.Bogatchev 15-04-2013 NFLEVL => YOMDIMV
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE YOMDIMV  , ONLY : TDIMV
USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE PARDIM   , ONLY : JPMXLE
USE SPECTRAL_FIELDS_DATA, ONLY: SPECTRAL_FIELD
!     ------------------------------------------------------------------

IMPLICIT NONE
TYPE(TDIMV), INTENT(IN) :: YDDIMV
LOGICAL           ,INTENT(IN)    :: LDREAD 
TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSP
!     ------------------------------------------------------------------

REAL(KIND=JPRB), SAVE :: ZMEANU(JPMXLE), ZMEANV(JPMXLE)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EUVCOPY',0,ZHOOK_HANDLE)
ASSOCIATE( &
 & NFLEVL=>YDDIMV%NFLEVL)
!     ------------------------------------------------------------------

!*       1.    COPY MEAN WIND
!              --------------

IF (LDREAD) THEN
!ab IF (.NOT.ALLOCATED(SPA3%SP1D)) THEN
!ab   ALLOCATE(SPA3%SP1D(NFLEVL,2))
!ab   IF (LALLOPR) THEN
!ab     WRITE(NULOUT,'('' ARRAY '',A10,'' ALLOCATED'',8I8)')&
!ab      & 'SPA3%SP1D     ',SIZE(SPA3%SP1D),SHAPE(SPA3%SP1D)  
!ab   ENDIF
!    YDSP%UB => YDSP%SP1D(1:NFLEVL,1)
!    YDSP%VB => YDSP%SP1D(1:NFLEVL,2)
!ab ENDIF
  YDSP%UB(1:NFLEVL)  = ZMEANU(1:NFLEVL)
  YDSP%VB(1:NFLEVL)  = ZMEANV(1:NFLEVL)
  YDSP%SP1D(1:NFLEVL,1) = ZMEANU(1:NFLEVL)
  YDSP%SP1D(1:NFLEVL,2) = ZMEANV(1:NFLEVL)
ELSE
  ZMEANU(1:NFLEVL) = YDSP%UB(1:NFLEVL)
  ZMEANV(1:NFLEVL) = YDSP%VB(1:NFLEVL)
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('EUVCOPY',1,ZHOOK_HANDLE)
END SUBROUTINE EUVCOPY
