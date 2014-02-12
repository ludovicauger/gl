SUBROUTINE TM5_CLOUD_INFO(KIDIA, KFDIA, KLON, KLEV, pres, PLWC, PIWC, PCC, &
 &                PTAU_SURF, PTAU_C, PCLOUDFRAC)
!**   DESCRIPTION 
!     ----------
!
!   Part of TM5 routines for IFS chemistry: 
!   The evaluation of the limiting cloud fraction and cloud optical thickness,
!   to be used in the photolysis 
!
!
!
!**   INTERFACE.
!     ----------
!          *TM5_cloud_info* IS CALLED FROM *CHEM_tm5*.

! INPUTS:
! -------
! KIDIA :  Start of Array  
! KFDIA :  End  of Array 
! KLON  :  Length of Arrays 
! KLEV  :  Number of Levels
! PLWC/PIWC/PCC : IFS cloud parameters
!
! OUTPUTS:
! -------
! PTAU_C  (KLON,KLEV)     : optical thickness clouds above level
! PTAU_SURF  (KLON)       : cloud optical thickness above surface
! Pcloudfrac              : maximum cloud cover in the column
!
! LOCAL:
! -------
!
!
!     AUTHOR.
!     -------
!        VINCENT HUIJNEN    *KNMI*
!        TM5-community    
!
!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 2009-09-08


USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

!-----------------------------------------------------------------------
!*       0.1  ARGUMENTS
!             ---------

INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA , KFDIA , KLON , KLEV
REAL(KIND=JPRB),INTENT(IN)   :: pres(KLON,0:KLEV)                  
REAL(KIND=JPRB),INTENT(IN)   :: PLWC(KLON,0:KLEV)                  
REAL(KIND=JPRB),INTENT(IN)   :: PIWC(KLON,0:KLEV)    
REAL(KIND=JPRB),INTENT(IN)   :: PCC(KLON,KLEV)    

REAL(KIND=JPRB),INTENT(OUT)   :: PTAU_C(KLON,KLEV)    
REAL(KIND=JPRB),INTENT(OUT)   :: PTAU_SURF(KLON)    
REAL(KIND=JPRB),INTENT(OUT)   :: PCLOUDFRAC(KLON)    

! * LOCAL 
REAL(KIND=JPRB)    :: ZHOOK_HANDLE



REAL(KIND=JPRB),PARAMETER                  :: reff    = 8.e-6  ! eff cloud radius
REAL(KIND=JPRB),PARAMETER                  :: cryslen = 2.5e-4 ! crystal length
REAL(KIND=JPRB),PARAMETER                  :: crysasp = 2.5 ! aspect ratio l/d
REAL(KIND=JPRB),PARAMETER                  :: crysfac = (1 + 2.3 * crysasp) / cryslen  
 ! density of pure water at 0 deg C
REAL(KIND=JPRB),PARAMETER                  ::  rol   = 1000.         ! kg/m^3
! density of ice water at 0 deg C
REAL(KIND=JPRB),PARAMETER                  ::  roi   = 917.          ! kg/m^3
REAL(KIND=JPRB),PARAMETER                  ::  grav  = 9.81
! *
REAL(KIND=JPRB)    ::  ZWC(KLON,KLEV)
REAL(KIND=JPRB)    ::  ZMAXTAU
INTEGER(KIND=JPIM) ::  ISAVE
! * counters
INTEGER(KIND=JPIM) :: JK, JL

!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------

! chemistry scheme name - this will later also come from external input

IF (LHOOK) CALL DR_HOOK('TM5_CLOUD_INFO',0,ZHOOK_HANDLE )


!!
!! calculate tauc, use thresholds to account for clouds
!!
DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    IF (PCC(JL,JK) > 0.01) THEN
       PTAU_C(JL,JK)  = 0.0
       IF (PLWC(JL,JK) > 1.e-10_JPRB) PTAU_C(JL,JK)  = &
         & PLWC(JL,JK)*(1.5_JPRB/reff)*(pres(JL,JK)-pres(JL,JK-1_JPIM))/rol/grav
       IF (PIWC(JL,JK) > 1.e-10_JPRB) PTAU_C(JL,JK)  = PTAU_C(JL,JK) + &
         & PIWC(JL,JK)*crysfac*(pres(JL,JK)-pres(JL,JK-1_JPIM))/roi/grav
    ELSE
       PTAU_C(JL,JK)  = 0.0_JPRB
    ENDIF
  ENDDO
ENDDO

DO JL=KIDIA,KFDIA
   ZMAXTAU = 0.0_JPRB
   ISAVE = -1_JPIM
   DO JK=1,KLEV 
      if(PTAU_C(JL,JK) > ZMAXTAU) THEN 
         ZMAXTAU = PTAU_C(JL,JK)
         ISAVE = JK
      ENDIF
   ENDDO
   IF (ISAVE /= -1_JPIM) THEN
      PCLOUDFRAC(JL) = max(1.0e-7_JPRB,min(PCC(JL,ISAVE),1._JPRB))
   ELSE
      PCLOUDFRAC(JL) = 1.0e-7_JPRB
   ENDIF
ENDDO


!PCLOUDFRAC=max(1e-7_JPRB,PCLOUDFRAC)! avoid division by zero. This is now done above
DO JK=1,KLEV
   DO JL=KIDIA,KFDIA
      !scale to cloudy fraction (temp in ZWC)
      ZWC(JL,JK) = PTAU_C(JL,JK)/PCLOUDFRAC(JL)
   ENDDO
ENDDO

! for radiative transfer: calculate clouds above the level!!

DO JL=KIDIA,KFDIA
   PTAU_C(JL,1_JPIM) = MAX(0.0_JPRB, 0.5_JPRB*ZWC(JL,1_JPIM))
ENDDO

!cmk check.....should air mass be used?
DO JK=2,KLEV
   DO JL=KIDIA,KFDIA
      PTAU_C(JL,JK) = MAX(0.0_JPRB, PTAU_C(JL,JK-1_JPIM) + 0.5_JPRB*(ZWC(JL,JK)+ZWC(JL,JK-1_JPIM)))
   ENDDO
ENDDO


! cloud optical thickness above surface

DO JL=KIDIA,KFDIA
   PTAU_SURF(JL) = MAX(0.0_JPRB,  PTAU_C(JL,KLEV) + 0.5_JPRB*ZWC(JL,KLEV))
ENDDO


IF (LHOOK) CALL DR_HOOK('TM5_CLOUD_INFO',1,ZHOOK_HANDLE )
END SUBROUTINE TM5_CLOUD_INFO

