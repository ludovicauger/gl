SUBROUTINE RTL_SCREEN(ROBODY,SATHDR, & 
                    & KLEN,KSENSOR,KMW)

!**** *rtl_screen* - Microwindow, cloud and height screening for limb radiances

!     N. Bormann             ECMWF          2004/11/22

!     PURPOSE
!     -------
!     Reject data not selected in microwindows (if provided).
!     Reject cloud affected sweeps, and sweeps with too high tangent heights.

!**   INTERFACE
!     ---------

!    CALL rtl_screen(klen,ksensor,kmw) 
!     WHERE KLEN      = Number of observations.
!           KSENSOR   = Sensor ID
!           KMW       = RT or MW index number

!     rtl_screen is called from HRETR

!**   METHOD
!     ------
!     Channel selection uses the channel selection information in
!     Y_LIMB_CHAN_SEL which is read under rtl_setup.
!     Cloud screening is based on the Remedios and Spang cloud index,
!     and an absolute threshold on the clearest MIPAS channel.


!**   EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------
!     Niels Bormann      2004/11/22 : Original
!     -------------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM, JPRB, JPRD
<<<<<<< HEAD
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
=======
USE YOMHOOK   ,ONLY : LHOOK, DR_HOOK
>>>>>>> mf-CY46T1_bf.02
USE YOMANCS   ,ONLY : RMDI
USE YOMLIMB   ,ONLY : MSENSOR_MIPAS,                              &  
 &  PP_MIPAS_ZCLOUD_THRESH, PP_MIPAS_CI_THRESH, PP_MIPAS_WR_THRESH, &
 &  PP_MIPAS_ZTAN_MAX, PP_MIPAS_ZTAN_MIN, LQTAN_PRES, &
 &  Y_LIMB_CHAN_SEL, Y_LIMB_CHAN_SEL_T
USE YOMLUN    ,ONLY : NULOUT
USE YOMNMEV  , ONLY : ND1EVENT 
USE PARCMA    ,ONLY : JPMX_LIMB_TAN

USE VARNO_MODULE, ONLY : VARNO
USE IFS_DBASE_VIEW_MOD, ONLY: IFS_DBASE_VIEW

IMPLICIT NONE

TYPE(IFS_DBASE_VIEW), INTENT(INOUT)  :: ROBODY,SATHDR 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSENSOR
INTEGER(KIND=JPIM),INTENT(IN)    :: KMW

! local variables           
           
TYPE(Y_LIMB_CHAN_SEL_T), POINTER :: YLMW

INTEGER(KIND=JPIM) :: JBODY, JOBS, JTAN, JHGT            ! loops
INTEGER(KIND=JPIM) :: INTAN, ITAN
INTEGER(KIND=JPIM) :: ICHAN
INTEGER(KIND=JPIM) :: IRAD

INTEGER(KIND=JPIM) :: IDX(JPMX_LIMB_TAN)

LOGICAL         :: LLCLOUDY(JPMX_LIMB_TAN)
LOGICAL         :: LLZOUT(JPMX_LIMB_TAN)

REAL(KIND=JPRB) :: ZCLOUD_INDEX
REAL(KIND=JPRB) :: ZWINDOW_RAD
REAL(KIND=JPRB) :: ZZTAN
REAL(KIND=JPRB) :: ZPTAN

INTEGER(KIND=JPIM) :: IDX_ZTAN
INTEGER(KIND=JPIM) :: IDX_PTAN
INTEGER(KIND=JPIM) :: IDX_CLOUD_INDEX
INTEGER(KIND=JPIM) :: IDX_WINDOW_RAD

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "fcobs.func.h"


!=============================================

! loop through each observation

IF (LHOOK) CALL DR_HOOK('RTL_SCREEN',0,ZHOOK_HANDLE)

!*       1) Channel selection


YLMW => Y_LIMB_CHAN_SEL(KMW)

IF(YLMW%ACTIVE)THEN

  ! Find indices to first element of ODB array columns (used later)
  IDX_ZTAN = SATHDR%GET_COLUMN_INDEX("ztan_1@limb")
  IDX_PTAN = SATHDR%GET_COLUMN_INDEX("ptan_1@limb")
  IDX_CLOUD_INDEX = SATHDR%GET_COLUMN_INDEX("cloud_index_1@limb")
  IDX_WINDOW_RAD = SATHDR%GET_COLUMN_INDEX("window_rad_1@limb")

  DO JOBS = 1, KLEN

!        1.1) Set up index pointers for height mask

    INTAN = SATHDR%LIMB%NTAN(JOBS)

    IDX(:) = -1
    DO JTAN = 1, INTAN
      ZZTAN = SATHDR%DATA(JOBS, IDX_ZTAN+(JTAN-1))
      DO JHGT = YLMW%NHEIGHT, 1, -1
        IDX(JTAN) = JHGT
        IF ( ZZTAN > YLMW%MSK_HEIGHTS(JHGT) ) EXIT
      ENDDO
      IF ( ZZTAN <= YLMW%MSK_HEIGHTS(1) ) IDX(JTAN) = -1
    ENDDO

!       1.2) Loop through body entries and select

    DO JBODY = ROBODY%REPORT_START_ROW(JOBS),ROBODY%REPORT_END_ROW(JOBS)
           
      IF(ROBODY%BODY%VARNO(JBODY) /= VARNO%LIMB_RADIANCE ) CYCLE

      ICHAN = NINT(ROBODY%BODY%VERTCO_REFERENCE_1(JBODY))
      ITAN  = NINT(ROBODY%BODY%VERTCO_REFERENCE_2(JBODY))

      ZZTAN = SATHDR%DATA(JOBS, IDX_ZTAN+(ITAN-1))

      ! Height outside MW boundaries
      IF ( ZZTAN > YLMW%HEIGHT_UP(ICHAN) .OR. IDX(ITAN) < 1 ) THEN
        ROBODY%BODY%DATUM_STATUS(JBODY) = ZCHSTAT_REJECT( ROBODY%BODY%DATUM_STATUS(JBODY))
        ROBODY%BODY%DATUM_EVENT1(JBODY) = &
       &    ZCHEV1(ROBODY%BODY%DATUM_EVENT1(JBODY),ND1EVENT%LEVEL_SELECTION)
        CYCLE
      ENDIF

!      ! Apply height mask
      IF ( .NOT. YLMW%MSK(ICHAN,IDX(ITAN)) ) THEN
        ROBODY%BODY%DATUM_STATUS(JBODY) = ZCHSTAT_REJECT( ROBODY%BODY%DATUM_STATUS(JBODY))
        ROBODY%BODY%DATUM_EVENT1(JBODY) = &
       &    ZCHEV1(ROBODY%BODY%DATUM_EVENT1(JBODY),ND1EVENT%LEVEL_SELECTION)
      ENDIF
  
    ENDDO
  ENDDO

ENDIF

!*       2) Cloud and height screening for MIPAS


IF(KSENSOR == MSENSOR_MIPAS)THEN

  DO JOBS = 1, KLEN

!*       2.1) See which sweeps are cloudy or out of range


    LLCLOUDY(:) = .FALSE.
    LLZOUT(:)   = .FALSE.
    INTAN = SATHDR%LIMB%NTAN(JOBS)
    DO JTAN = 1, INTAN
      ZCLOUD_INDEX = SATHDR%DATA(JOBS, IDX_CLOUD_INDEX+(JTAN-1))
      ZWINDOW_RAD  = SATHDR%DATA(JOBS, IDX_WINDOW_RAD+(JTAN-1))
      ZZTAN        = SATHDR%DATA(JOBS, IDX_ZTAN+(JTAN-1))
      ZPTAN        = SATHDR%DATA(JOBS, IDX_PTAN+(JTAN-1))

      IF(       ZZTAN  <=  PP_MIPAS_ZCLOUD_THRESH            &
       & .AND. (     ZCLOUD_INDEX <= PP_MIPAS_CI_THRESH      &
       &        .OR.  ZWINDOW_RAD >= PP_MIPAS_WR_THRESH )) THEN
        LLCLOUDY(JTAN) = .TRUE.
        WRITE(NULOUT,'(A,3(f10.3,2x))')                               &
         &       'RTL_SCREEN: Rejecting cloudy sweep: ZTAN,CI,WR:',   &
         &       ZZTAN, ZCLOUD_INDEX, ZWINDOW_RAD
      ENDIF

      IF( ZZTAN >= PP_MIPAS_ZTAN_MAX .OR. ZZTAN <= PP_MIPAS_ZTAN_MIN  &
       &  .OR. ( LQTAN_PRES                          &
       &         .AND. ( ZPTAN == RMDI .OR. ZPTAN <= 0.0_JPRB ) ) ) THEN
        LLZOUT(JTAN) = .TRUE.
        WRITE(NULOUT,'(A,2(e13.6,2x))')                               &
         &       'RTL_SCREEN: Rejecting sweep with bad height: ZTAN,PTAN:', &
         &       ZZTAN, ZPTAN
        
      ENDIF

    ENDDO

!*       2.2) Loops through individual radiances and reject those from
!*            a flagged sweep

    IRAD = 0
    DO JBODY = ROBODY%REPORT_START_ROW(JOBS),ROBODY%REPORT_END_ROW(JOBS)
           
      IF(ROBODY%BODY%VARNO(JBODY) /= VARNO%LIMB_RADIANCE ) CYCLE

      ITAN = NINT(ROBODY%BODY%VERTCO_REFERENCE_2(JBODY))

      IF( LLCLOUDY(ITAN) .OR. LLZOUT(ITAN) )THEN
        ROBODY%BODY%DATUM_STATUS(JBODY) = ZCHSTAT_REJECT( ROBODY%BODY%DATUM_STATUS(JBODY))
        IRAD = IRAD + 1
        IF( LLCLOUDY(ITAN) ) &
          & ROBODY%BODY%DATUM_EVENT1(JBODY) = &
          &     ZCHEV1(ROBODY%BODY%DATUM_EVENT1(JBODY),ND1EVENT%DATUM_REDUNDANT)
        IF( LLZOUT(ITAN) ) &
          & ROBODY%BODY%DATUM_EVENT1(JBODY) = &
          &     ZCHEV1(ROBODY%BODY%DATUM_EVENT1(JBODY),ND1EVENT%VERTPOS_OUTRANGE)
      ENDIF

    ENDDO

    WRITE(NULOUT,'(A,I8)')                                        &
      &       'RTL_SCREEN: Number of radiances rejected:', IRAD

  ENDDO

ENDIF

IF (LHOOK) CALL DR_HOOK('RTL_SCREEN',1,ZHOOK_HANDLE)


END SUBROUTINE RTL_SCREEN
