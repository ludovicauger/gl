SUBROUTINE GPSRO_OBERROR(ROBODY,SATHDR, & 
                       & KLEN)

!**** *gpsro_oberror* - Assigns the observation errors.

!     S. Healy             ECMWF          2004/10/26
!     Based on a EUMETSAT GRAS-SAF routine that was Dr'd automatically by the CY27 merge.  

!     PURPOSE
!     -------
!     It assigns the GPSRO observation errors:

!**   INTERFACE
!     ---------

!    CALL gpsro_oberror(klen) 
!     WHERE KLEN      = Number of observations.

!     gpsro_oberror is called from HRETR

!**   METHOD
!     ------

!**   EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------
!     Sean Healy      2004/10/26 : Original
!     Paul Poli       2006/08/28 : Added writing of MDBOER for MF
!     Paul Poli       2007/03/06 : Added a stratospheric obs error estimate
!     A.Bogatchev : 26-Oct-2007 removing of severe breaks of coding rools
!     -------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LECMWF
USE YOMANCS  , ONLY : RMDI
USE YOMCOCTP , ONLY : NLIMB
USE IFS_DBASE_VIEW_MOD, ONLY: IFS_DBASE_VIEW
USE YOMCOSJO , ONLY : SIGMAO_COEF

IMPLICIT NONE

TYPE(IFS_DBASE_VIEW), INTENT(INOUT)  :: ROBODY,SATHDR 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN 
! local variables           
           
INTEGER(KIND=JPIM) :: I,I_K                  ! loops
REAL(KIND=JPRB) :: Z_ROC                     ! radius of curvature
REAL(KIND=JPRB) :: Z_FRAC,Z_FRAC1,Z_FRAC2    ! fractional errors
REAL(KIND=JPRB) :: ZED                       ! impact height
REAL(KIND=JPRB) :: Z_OBERROR                 ! ob error value
REAL(KIND=JPRB) :: Z_ALPHA,Z_A               ! observed bending angle and impact parameter
REAL(KIND=JPRB) :: ZHOOK_HANDLE


! loop through each ob

IF (LHOOK) CALL DR_HOOK('GPSRO_OBERROR',0,ZHOOK_HANDLE)
IF (.NOT.(LECMWF)) THEN
   Z_FRAC1 = 0.05_JPRB
   Z_FRAC2 = 0.01_JPRB
ELSE
   Z_FRAC1 = 0.2_JPRB
   Z_FRAC2 = 0.0125_JPRB
ENDIF

DO I = 1, KLEN

! radius of curvature at each location

  Z_ROC = SATHDR%GNSSRO%RADCURV(I)
   
! extract the data from ROBODY%DATA

  DO I_K = ROBODY%REPORT_START_ROW(I),ROBODY%REPORT_END_ROW(I)
      
! impact parameter
      
    Z_A = ROBODY%BODY%VERTCO_REFERENCE_1(I_K) 

      
! bending angle      

    Z_ALPHA = ROBODY%BODY%OBSVALUE(I_K)
      
! initially set the obs error to missing data 

    ROBODY%ERRSTAT%FINAL_OBS_ERROR(I_K) = RMDI
    IF (.NOT.(LECMWF)) ROBODY%ERRSTAT%OBS_ERROR(I_K) = RMDI

! check not missing data
      
    IF (ABS(Z_ALPHA-RMDI) > 1.0E3_JPRB*SPACING(Z_ALPHA) .AND. &
       & ABS(Z_A    -RMDI) > 1.0E3_JPRB*SPACING(Z_A))     THEN  
           
! zed = 'impact height'

      ZED = Z_A - Z_ROC
      
      IF ( ZED > 1.0E4_JPRB) THEN
 
            Z_FRAC = Z_FRAC2

      ELSE
 
! fractional error falls with height between surface and 10km.      

        Z_FRAC = Z_FRAC1 + (Z_FRAC2-Z_FRAC1)*ZED/1.0E4_JPRB     
      
      ENDIF

! include 3 microradian ionospheric lower limit

      Z_OBERROR = MAX(MIN(Z_FRAC*Z_ALPHA,0.01_JPRB),3.0E-6_JPRB)

! Modify sigmao with coefficient SIGMAO_COEF
IF(SIGMAO_COEF(NLIMB)/=1._JPRB) Z_OBERROR = Z_OBERROR * SIGMAO_COEF(NLIMB)

! Final observation error

      ROBODY%ERRSTAT%FINAL_OBS_ERROR(I_K) = Z_OBERROR
   
! Observation error

      IF (LECMWF) THEN
        ROBODY%ERRSTAT%OBS_ERROR(I_K) = Z_OBERROR
      ELSE
        ROBODY%ERRSTAT%OBS_ERROR(I_K) = ROBODY%ERRSTAT%FINAL_OBS_ERROR(I_K)
      ENDIF

   
    ENDIF
                
  ENDDO
              
ENDDO

IF (LHOOK) CALL DR_HOOK('GPSRO_OBERROR',1,ZHOOK_HANDLE)


END SUBROUTINE GPSRO_OBERROR
