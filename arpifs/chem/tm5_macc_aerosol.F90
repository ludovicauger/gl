SUBROUTINE TM5_MACC_AEROSOL ( KIDIA,KFDIA,KLON,KLEV, &
    &   PTAUT,PTAUB,PASY, &
    &   PTAUS_AER,PTAUA_AER, PMAER         )

 
!**   DESCRIPTION 
!     ----------
!
!   Part of TM5 routines for IFS chemistry: 
!
!
! assignment of aerosol optical depths 
! To be used for TM5 phosolysis at specific wavelengths.
! Interpolated from MACC fields
!
!------------------------------------------------------------------
!
!
!**   INTERFACE.
!     ----------
!          *TM5_MACC_AEROSOL* IS CALLED FROM *CHEM_tm5*.

! INPUTS:
! -------
! KIDIA :  Start of Array  
! KFDIA :  End  of Array 
! KLON  :  Length of Arrays 
! KLEV  :  NMBER OF LEVELS         (INPUT)
! PTAUT : Aerosol optical depth at 2 wavelengths
! TTAUB : absorption optical  depth at 2 wavelengths
! PASY  : asymmetry factor at 2 wavelengths.
!
! OUTPUTS:
! -------
!
! PMAER
! PTAUS_AER
! PTAUA_AER
!
! LOCAL:
! -------
!
!
!     AUTHOR.
!     -------
!
!        Jason Williams     *KNMI*
!         
!        TM5-community    
!
!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 2012-07-25


USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK
USE TM5_PHOTOLYSIS_NEW , ONLY : NBANDS_TROP, NGRID, WL_EFF, WL_AER

IMPLICIT NONE

!-----------------------------------------------------------------------
!*       0.1  ARGUMENTS
!             ---------

INTEGER(KIND=JPIM),INTENT(IN)  :: KIDIA, KFDIA, KLON, KLEV
REAL(KIND=JPRB), INTENT(IN)    :: PTAUT(KLON,KLEV,2)
REAL(KIND=JPRB), INTENT(IN)    :: PTAUB(KLON,KLEV,2)
REAL(KIND=JPRB), INTENT(IN)    :: PASY (KLON,KLEV,2)

REAL(KIND=JPRB), INTENT(OUT)   :: PTAUS_AER(KLON,KLEV,NBANDS_TROP,NGRID)
REAL(KIND=JPRB), INTENT(OUT)   :: PTAUA_AER(KLON,KLEV,NBANDS_TROP,NGRID)
REAL(KIND=JPRB), INTENT(OUT)   :: PMAER(KLON,KLEV,NBANDS_TROP,NGRID)



! * LOCAL 

REAL(KIND=JPRB)    :: ZF1,ZF2
REAL(KIND=JPRB)    :: ZHOOK_HANDLE


! * counters
INTEGER(KIND=JPIM) :: JL, JK, JB


!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('TM5_MACC_AEROSOL',0,ZHOOK_HANDLE )


DO JB = 1,5
  ! For these wavelengths don't interpolate the asymetry.
  !  just take its value at lowest wavelength.
  ! For AOD, assume AOD(lambda) ~ lambda^(-1), so:
  ! AOD(lambda) = AOD(lambda=340) *(340/lambda)
  DO JK=1,KLEV 
    DO JL=KIDIA,KFDIA 
     ! Fill Absorption aerosol layer
     PTAUA_AER(JL,JK,JB,1)=PTAUB(JL,JK,1)*WL_AER(1)/WL_EFF(JB)
     PTAUA_AER(JL,JK,JB,2)=PTAUB(JL,JK,1)*WL_AER(1)/WL_EFF(JB)
 
     ! Fill scattering aerosol layer: scattering = total - absorption
     PTAUS_AER(JL,JK,JB,1)=(PTAUT(JL,JK,1)-PTAUB(JL,JK,1))*WL_AER(1)/WL_EFF(JB)
     PTAUS_AER(JL,JK,JB,2)=(PTAUT(JL,JK,1)-PTAUB(JL,JK,1))*WL_AER(1)/WL_EFF(JB)
     
     PMAER(JL,JK,JB,1)=PASY(JL,JK,1)
     PMAER(JL,JK,JB,2)=PASY(JL,JK,1)
    ENDDO
  ENDDO
ENDDO
        
! Interpolate for the two largest wavelengths.
DO JB = 6 ,7  
  ZF1=(WL_EFF(JB)-WL_AER(1)) / (WL_AER(2)-WL_AER(1))
  ! ensure validity
  ZF1=MAX(0._JPRB,MIN(1._JPRB,ZF1))
  ZF2=1.-ZF1
  DO JK=1,KLEV
    DO JL = KIDIA,KFDIA
      PTAUA_AER(JL,JK,JB,1)=ZF2*PTAUB(JL,JK,1)+ ZF1*PTAUB(JL,JK,2)
      PTAUA_AER(JL,JK,JB,2)=ZF2*PTAUB(JL,JK,1)+ ZF1*PTAUB(JL,JK,2)
    
      PTAUS_AER(JL,JK,JB,1)=MAX(0._JPRB,ZF2*(PTAUT(JL,JK,1)-PTAUB(JL,JK,1))+ ZF1*(PTAUT(JL,JK,2)-PTAUB(JL,JK,2)))
      PTAUS_AER(JL,JK,JB,2)=MAX(0._JPRB,ZF2*(PTAUT(JL,JK,1)-PTAUB(JL,JK,1))+ ZF1*(PTAUT(JL,JK,2)-PTAUB(JL,JK,2)))
      IF (PTAUS_AER(JL,JK,JB,1) > 0._JPRB ) THEN
        PMAER(JL,JK,JB,1)=ZF2*PASY(JL,JK,1)+ZF1*PASY(JL,JK,2)
        PMAER(JL,JK,JB,2)=ZF2*PASY(JL,JK,1)+ZF1*PASY(JL,JK,2)
      ELSE
        PMAER(JL,JK,JB,1)=0._JPRB
        PMAER(JL,JK,JB,2)=0._JPRB
      ENDIF
    ENDDO
  ENDDO
ENDDO
  

IF (LHOOK) CALL DR_HOOK('TM5_MACC_AEROSOL',1,ZHOOK_HANDLE )
END SUBROUTINE TM5_MACC_AEROSOL

