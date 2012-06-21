      SUBROUTINE SETCH(ISERIES,ISATID,ISUBTYPE,IRETYP,NCH,KCH)

! ROUTINE.
! --------
!     SETCH   

! PURPOSE.
! --------
!     ROUTINE CALLED BY ADVAR TO SET NUMBER OF CHANNELS AND THEIR
!     INDICES TO BE USED IN THE 1DVAR ADJUSTMENT (OR USED TO SPECIFY
!     CHANNELS REQUIRED IN RT MODEL)

! INTERFACE.
! ----------
!     CALL SETCH(ISERIES,ISATID,ISUBTYPE,IRETYP,NCH,KCH) 

! INPUT.
! ------
!   ISERIES  - satellite series index in available list
!   ISATID   - satellite id index in available list
!   ISUBTYPE - satellite subtype id in available list                                      
!   IRETYP   - cloud clearing path                               

! OUTPUT.
! -------
!   NCH  - number channels to be used                        
!   KCH  - array  channel indices                            

! EXTERNALS.
! ----------
!       NONE
!
! AUTHOR.
! -------
! Tony McNally (July 95)
! Converted to F90 by Brett Harris (Jun 97)
! Rose Munro (97) Modified to include multpiple satellite series, id's and subtypes
#include "param_1dvar.h"
! Dummy Variables

      INTEGER :: SERIES, SATID, SUBTYPE, SUBOFF

      INTEGER, INTENT(IN)  :: ISERIES, ISATID, ISUBTYPE, IRETYP
      INTEGER, INTENT(OUT) :: NCH, KCH(JPTCHAN_USED)

! Common Blocks

#include "comidsat.h"
#include "comfmch.h"
#include "com1dch.h"


! Start of Routine
! ----------------

! Check satellite id's are within the allowed range for each series

      SERIES  = KSERIES(ISERIES)
      SATID   = KSATID(ISERIES,ISATID)
      SUBTYPE = KSUBTYPE(ISERIES,ISUBTYPE)

      SELECT CASE(SERIES)
      CASE(1)      
        IF ((SATID < 5) .OR. (SATID > 14))
     *    CALL ABOR1('TOVSCODE - SETCH: TOVS ID ERROR')
      CASE(3)
        IF ((SATID < 5) .OR. (SATID > 6))
     *    CALL ABOR1('TOVSCODE - SETCH: METEOSAT ID ERROR')
      CASE(4)      
        IF ((SATID < 8) .OR. (SATID > 9))
     *    CALL ABOR1('TOVSCODE - SETCH: GOES ID ERROR')
      END SELECT

!  Select channels on basis of retrieval type

      SELECT CASE(IRETYP)
      CASE(32)
        NCH = N1DCHAN(ISERIES,ISATID,ISUBTYPE,1)
        KCH(1:NCH)= K1DCHAN(ISERIES,ISATID,ISUBTYPE,1,1:NCH)
      CASE(16)
        NCH = N1DCHAN(ISERIES,ISATID,ISUBTYPE,2)
        KCH(1:NCH)= K1DCHAN(ISERIES,ISATID,ISUBTYPE,2,1:NCH)
      CASE(8)
        NCH = N1DCHAN(ISERIES,ISATID,ISUBTYPE,3)
        KCH(1:NCH)= K1DCHAN(ISERIES,ISATID,ISUBTYPE,3,1:NCH)
      CASE(4)                                  ! all channels
        NCH = NFMCHAN(ISERIES,ISATID,ISUBTYPE)
        KCH(1:NCH) = KFMCHAN(ISERIES,ISATID,ISUBTYPE,1:NCH)
      CASE DEFAULT
        CALL ABOR1('TOVSCODE - SETCH: TYPE ERROR')
      END SELECT

!  Check number of channels assigned is not greater than the maximum number allowed for the 
!  requested satellite series, id and subtype

      IF (NCH > JPTCHAN)
     *  CALL ABOR1('TOVSCODE - SETCH: NCH > JPTCHAN')

! End of Routine
! --------------

      RETURN
      END SUBROUTINE SETCH
