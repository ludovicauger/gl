      SUBROUTINE CHKTB(ISERIES,ISUBTYPE,NCH,KCH,TBM,TBB,PSSVB,
     & KSFTYP,XLAT,IFAIL)       

! ROUTINE.
! --------
!     CHKTB  

! PURPOSE.
! --------
!     ROUTINE CALLED BY ADVAR TO CHECK BACKGROUND AND MEASURED TB

! INTERFACE.
! ----------
!     CALL CHKTB(ISERIES,ISUBTYPE,NCH,KCH,TBM,TBB,PSSVB,
!       KSFTYP,XLAT,IFAIL)          

! INPUT.
! ------

!   ISERIES  - series index for window channel selection
!   ISUBTYPE - subtype index for window channel selection
!   NCH      - number of channels 
!   KCH      - indices of channels
!   TBM      - measured brightness temperatures
!   TBB      - background brightness temperatures
!   PSSVB    - model surface skin variables (to detect sea ice)
!   KSFTYP   - surface type
!   XLAT     - TOVS observation latitude

! OUTPUT.
! -------
!   IFAIL   - error code (0=OK)

! EXTERNALS.
! ----------
!       NONE

! AUTHOR.
! -------
! Tony McNally (July 95)
! Converted to F90 by Brett Harris (Jun 97)
! Modified for use over land R Saunders (April 98)
! Modified for new interface Rose Munro (Aug 98)

! Declarations
! ------------

!  Parameter Statements

      USE YOMLUN, ONLY : NULOUT

#include "param_1dvar.h"
#include "comidsat.h"

      INTEGER, PARAMETER :: JPSFTYP=3     ! number of TOVS surface types

!  Dummy Variables

      INTEGER, INTENT(IN)  :: ISERIES, ISUBTYPE
      INTEGER, INTENT(IN)  :: NCH
      INTEGER, INTENT(IN)  :: KCH(NCH)
      REAL,    INTENT(IN)  :: TBM(NCH), TBB(NCH), XLAT
      REAL,    INTENT(IN)  :: PSSVB(JPRTSSV)
      INTEGER, INTENT(IN)  :: KSFTYP
      INTEGER, INTENT(OUT) :: IFAIL

!  Local Variables

      REAL :: DTB(NCH)
      REAL :: DTBWDW, COLDLIM, WARMLIM

      INTEGER :: SERIES,SUBTYPE ! Series and subtype number for window 
                                ! channel selection
      INTEGER :: IWDWSEL, JCH

! Start of routine
! ----------------

!  Get series number
      SERIES  = KSERIES(ISERIES)
      SUBTYPE = KSUBTYPE(ISERIES,ISUBTYPE)

!  Apply gross check to TBs

      DO JCH=1, NCH
        IF ((TBM(JCH) < 150.0) .OR. (TBM(JCH) > 350.0)) THEN
          WRITE(NULOUT,*) 
     *    'MEASUREMENT PROBLEM:', KCH(JCH), '=', TBM(JCH)
          IFAIL = 900 + KCH(JCH)     
          RETURN                                  
        ENDIF
      ENDDO

      DO JCH=1, NCH
        IF ((TBB(JCH) < 150.0) .OR. (TBB(JCH) > 350.0)) THEN
          WRITE(NULOUT,*) 
     *    'MODEL TB PROBLEM:', KCH(JCH), '=', TBM(JCH)
          IFAIL = 700 + KCH(JCH)            
          RETURN                           
        ENDIF
      ENDDO

!  Apply gross check to TB departures

      DO JCH=1, NCH
        DTB(JCH) = TBM(JCH) - TBB(JCH)
        IF ( (SERIES .NE. 3) .AND. 
     *    ((DTB(JCH) < -20.0) .OR. (DTB(JCH) > 20.0)) ) THEN
           WRITE(NULOUT,*) 
     *    'DELTA TB PROBLEM:', KCH(JCH), '=', DTB(JCH)
          IFAIL = 600 + KCH(JCH)     
          RETURN                                  
        ELSE IF ( (SERIES .EQ. 3) .AND. 
     *    ((DTB(JCH) < -8.0) .OR. (DTB(JCH) > 8.0)) ) THEN
           WRITE(NULOUT,*) 
     *    'DELTA TB PROBLEM:', KCH(JCH), '=', DTB(JCH)
          IFAIL = 600 + KCH(JCH)     
          RETURN                                  
        ENDIF
      ENDDO

!  Apply specific cloud check to window channels

      IF (JPTWINCHAN(SERIES,SUBTYPE) /= 0) THEN

        DTBWDW  = 0.0
        WARMLIM = 20.0
        IWDWSEL = JPTWINCHAN(SERIES,SUBTYPE)

        IF ((KSFTYP == 1) .AND. (PSSVB(1) > 271.45)) THEN
          COLDLIM = -4.0
        ELSEIF ((KSFTYP == 1) .AND. (PSSVB(1) <= 271.45)) THEN
          COLDLIM = -10.0
        ELSEIF (KSFTYP == 0 .AND. XLAT <= 20.) THEN
          COLDLIM = -6.0
        ELSEIF (KSFTYP == 0 .AND. XLAT > 20.) THEN
          COLDLIM = -3.0
          WARMLIM = 3.0
        ENDIF
!
        DO JCH=1, NCH
          IF (KCH(JCH) == IWDWSEL ) DTBWDW = DTB(JCH) 
        END DO
!        
        IF (DTBWDW < COLDLIM .OR. DTBWDW > WARMLIM) THEN
!         WRITE(NULOUT,*) 'WINDOW CH PROBLEM:', 
!     &   IWDWSEL, '=', DTBWDW, KSFTYP
          IFAIL = 100
        ENDIF
      ENDIF  
!
! End of Routine
! --------------

      RETURN
      END SUBROUTINE CHKTB
