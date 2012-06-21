       SUBROUTINE RTMOD(PAV,PSAV,PSSV,PCV,PEMIS,PPRES,NCHAN,KCHAN,
     *                 ISERIES,ISATID,ISUBTYPE,TB,BCOR,IFAIL,IFAILPRF)   

! ROUTINE.
! --------
!     RTMOD 

! PURPOSE.
! --------
!     ROUTINE CALLED BY ADVAR TO SIMPLIFY INTERFACE TO RTTOV 
!     FORWARD MODEL (WHEN MANY PARAMETERS ARE FIXED)             

! INTERFACE.
! ----------
!      CALL RTMOD(PAV,PSAV,PSSV,PCV,PEMIS,PPRES,NCHAN,KCHAN,
!                 ISERIES,ISATID,ISUBTYPE,TB,BCOR,IFAIL,IFAILPRF)   

! INPUT.
! ------

!   PAV      - Atmospheric profile variables (JPRTLEV,JPRTAV)
!   PSAV     - Surface air variables (JPRTSAV)
!   PSSV     - Surface skin variables (JPRTSSV)
!   PCV      - Cloud variables (JPRTCV)
!   PEMIS    - Emmissivity as a function of channel number (NCHAN)
!   PPRES    - Pressure levels (hPa) of atmospheric profile vectors (JPRTLEV)
!   NCHAN    - Number of channels to be processed
!   KCHAN    - Array of channel indices (NCHAN)
!   ISERIES  - Satellite series index in requested list
!   ISATID   - Satellite id index in requested list
!   ISUBTYPE - Satellite subtype index in requested list

! OUTPUT.
! -------
!   TB     - Array of brightness temps (NCHAN)
!   BCOR   - Bias corrections (NCHAN)                
!   IFAIL  - RTTOV array flag
!   IFAILPRF  - RTTOV bad profile flag

! EXTERNALS.
! ----------
!   RTTOVB - TOVS forward model                     

! AUTHOR.
! -------
! Tony McNally (July 95)
! Converted to F90 Brett Harris (Jun 97)
! Rose Munro (July 97) Modified to include multiple satellite series and subtypes 
! Rose Munro (July 98) Modified for new interface

#include "param_1dvar.h"
#include "cparam.h"

!  Dummy Variables

      INTEGER, INTENT(IN)  :: NCHAN
      INTEGER, INTENT(IN)  :: KCHAN(NCHAN)
      INTEGER, INTENT(IN)  :: ISERIES, ISATID, ISUBTYPE

      REAL,    INTENT(IN)  :: PAV(JPRTLEV,JPRTAV)
      REAL,    INTENT(IN)  :: PSAV(JPRTSAV)
      REAL,    INTENT(IN)  :: PCV(JPRTCV)
      REAL,    INTENT(IN)  :: PSSV(JPRTSSV)
      REAL,    INTENT(IN)  :: PPRES(JPRTLEV)
      REAL,    INTENT(IN)  :: PEMIS(NCHAN)

      REAL,    INTENT(OUT) :: TB(NCHAN)
      REAL,    INTENT(OUT) :: BCOR(NCHAN)

      INTEGER, INTENT(OUT) :: IFAIL, IFAILPRF

!  Common Blocks

#include "comidsat.h"
#include "comauxrt.h"

!  Local Variables

      INTEGER :: SERIES, SATID, SUBTYPE 
      INTEGER :: KPCHPF1
      PARAMETER (KPCHPF1=JPPF*JPCHUS)
       
      INTEGER :: KPFID(NCHAN)
      INTEGER :: KCHID(NCHAN)

      INTEGER :: KNPF, KNCHPF, KNLEV, ID, ICOEF

      INTEGER :: RTFAIL(JPNSAT) 
      REAL    :: PRAD(NCHAN)
      
      REAL    :: TAU(KPCHPF1,JPRTLEV),TAUSFC(KPCHPF1)
      REAL    :: RADOV(KPCHPF1,JPRTLEV),RADO(KPCHPF1)      

! Start of Routine
! ----------------

!  Check number of channels requested is not greater than the maximum allowed for the 
!  specified satellite series, id and subtype

      SERIES  = KSERIES(ISERIES)
      SATID   = KSATID(ISERIES,ISATID)
      SUBTYPE = KSUBTYPE(ISERIES,ISUBTYPE)

      IF (NCHAN > JPTCHAN) THEN
        IFAIL = 999
        CALL ABOR1('TOVSCODE - RTMOD: CHANNEL NUMBER PROBLEM')
      ENDIF

!  Fix parameters for call to RTTOV 

      IF (ISATID == 0) THEN
        IFAIL = 999
        CALL ABOR1('TOVSCODE - RTMOD: ISATID PROBLEM')
      ENDIF

      KNPF = 1  
      KNCHPF = NCHAN*1  
      KNLEV = JPRTLEV

      KPFID(1:NCHAN) = 1                ! 1,1,1...
      KCHID(1:NCHAN) = KCHAN(1:NCHAN)   ! 1,2,3...

      ID    = 0
      ICOEF = 0
      
      CALL TRANSLATE_ID(JPTSERIES_USED,NSERIES,NSATID,NSUBTYPE,
     *                  KSERIES,ISERIES,ISATID,ISUBTYPE,
     *                  ID,ICOEF)

      IF (ID == 0) THEN
        IFAIL = 999
        CALL ABOR1('TOVSCODE - RTMOD: ID PROBLEM')
      ENDIF
      IF (ICOEF == 0) THEN
        IFAIL = 999
        CALL ABOR1('TOVSCODE - RTMOD: ICOEF PROBLEM')
      ENDIF

      CALL RTTOVB(PAV,PSAV,PSSV,PCV,KNPF,KNLEV,JPRTAV,JPRTSAV,
     *   JPRTSSV,JPRTCV,PPRES,PANGL,PANGA,PANGS,PANGSA,PGRODY,
     *   KSURF,KNCHPF,KCHID,KPFID,PEMIS,PRAD,TB,RADOV,RADO,
     *   TAU,TAUSFC,BCOR,ICOEF,ISERIES,ISATID,ISUBTYPE,RTFAIL)

       IF (RTFAIL(ICOEF) > 9 )IFAILPRF = 887
       IF (RTFAIL(ICOEF) > 19 )IFAILPRF = 888

! End of Routine
! --------------

      RETURN
      END SUBROUTINE RTMOD










