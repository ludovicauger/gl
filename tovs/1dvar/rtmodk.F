       SUBROUTINE RTMODK(GAV,GSAV,GSSV,GCV,GEMIS,PPRES,
     *                   NCHAN,KCHAN,ISERIES,ISATID,ISUBTYPE,
     *                   PAV,PSAV,PSSV,PCV,PEMIS,IFAIL,IFAILPRF)

! ROUTINE.
! --------
!   RTMODK 

! PURPOSE.
! --------
!   ROUTINE CALLED BY ADVAR TO SIMPLIFY INTERFACE TO RTTOVK 
!   JACOBIAN FORWARD MODEL (WHEN MANY PARAMETERS ARE FIXED)             

! INTERFACE.
! ----------
!      CALL RTMODK(GAV,GSAV,GSSV,GCV,GEMIS,PPRES,
!    *      NCHAN,KCHAN,ISERIES,ISATID,ISUBTYPE,
!    *      PAV,PSAV,PSSV,PCV,PEMIS,IFAIL,IFAILPRF)

! INPUT.
! ------

!   PAV      - Atmospheric profile variables (JPRTLEV,JPRTAV)
!   PSAV     - Surface air variables (JPRTSAV)
!   PSSV     - Surface skin variables (JPRTSSV)
!   PCV      - Cloud variables (JPRTCV)
!   PEMIS    - Surface emissivities (NCHAN)
!   PPRES    - Pressure levels (hPa) of atmospheric profile vectors (JPRTLEV)
!   NCHAN    - Number of channels to be processed
!   KCHAN    - Array of channel indices (NCHAN)
!   ISERIES  - Satellite series index in requested list
!   ISATID   - Satellite id index in requested list
!   ISUBTYPE - Satellite subtype index in requested list

! OUTPUT.
! -------
!   GAV      - Transposed gradient of atmospheric profile variables (JPRTLEV,JPRTAV)
!   GSAV     - Transposed gradient of surface air variables (JPRTSAV)
!   GSSV     - Transposed gradient of surface skin variables (JPRTSSV)
!   GCV      - Transposed gradient of cloud variables (JPRTCV)
!   GEMIS    - Transposed gradient of surface emissivities (NCHAN)
!   IFAIL    - RTTOV array error flag
!   IFAILPRF - RTTOV profile error flag

! EXTERNALS.
! ----------
!   RTTOVBK  - Jacobian forward model                     

! AUTHOR.
! -------
! Tony McNally (July 95)
! Converted to F90 Brett Harris (Jun 97)
! Rose Munro (July 97) Modified to include multiple satellite series and subtypes
! Rose Munro (Aug 98) Modified for new interface

#include "param_1dvar.h"
#include "cparam.h"

!  Dummy Variables

      INTEGER, INTENT(IN)   :: NCHAN
      INTEGER, INTENT(IN)   :: KCHAN(NCHAN)
      INTEGER, INTENT(IN)   :: ISERIES, ISATID, ISUBTYPE

      REAL,    INTENT(IN)   :: PAV(JPRTLEV,JPRTAV)
      REAL,    INTENT(IN)   :: PSAV(JPRTSAV)
      REAL,    INTENT(IN)   :: PCV(JPRTCV)
      REAL,    INTENT(IN)   :: PSSV(JPRTSSV)
      REAL,    INTENT(IN)   :: PEMIS(NCHAN)
      REAL,    INTENT(IN)   :: PPRES(JPRTLEV)

      INTEGER, INTENT(OUT)  :: IFAIL, IFAILPRF

      REAL,    INTENT(OUT)  :: GAV(JPRTLEV,JPRTAV,NCHAN)
      REAL,    INTENT(OUT)  :: GSAV(JPRTSAV,NCHAN)
      REAL,    INTENT(OUT)  :: GCV(JPRTCV,NCHAN)
      REAL,    INTENT(OUT)  :: GSSV(JPRTSSV,NCHAN)
      REAL,    INTENT(OUT)  :: GEMIS(NCHAN)
              
!  Common Blocks

#include "comidsat.h"
#include "comauxrt.h"

!  Local Variables

      INTEGER :: SERIES, SUBTYPE

      INTEGER :: KPFID(NCHAN)
      INTEGER :: KCHID(NCHAN)
      REAL    :: PRAD(NCHAN)
      REAL    :: PTB(NCHAN)

      INTEGER :: KNPF, KNCHPF, KLENPF, ID, ICOEF 

      INTEGER :: RTFAIL(JPNSAT)

! Start of Routine
! ----------------

!  Check number of channels requested is not greater than the maximum 
!  allowed for the specified satellite series, id and subtype

      SERIES  = KSERIES(ISERIES)
      SUBTYPE = KSUBTYPE(ISERIES,ISUBTYPE)

      IF (NCHAN > JPTCHAN) THEN
        IFAIL = 999
        CALL ABOR1('TOVSCODE - RTMODK: CHANNEL NUMBER PROBLEM')
      ENDIF

!  Fix parameters for call to RTTOV

      IF (ISATID == 0) THEN
        IFAIL = 999
        CALL ABOR1('TOVSCODE - RTMODK: SATID PROBLEM')
      ENDIF

      KNPF = 1  
      KNCHPF = NCHAN*1  
      KLENPF = JPRTLEV

      KPFID(1:NCHAN) = 1                ! 1,1,1...
      KCHID(1:NCHAN) = KCHAN(1:NCHAN)   ! 1,2,3...

      ID    = 0
      ICOEF = 0

      CALL TRANSLATE_ID(JPTSERIES_USED,NSERIES,NSATID,NSUBTYPE,
     *                  KSERIES,ISERIES,ISATID,ISUBTYPE,
     *                  ID,ICOEF)

      IF (ID == 0) THEN
        IFAIL = 999
        CALL ABOR1('TOVSCODE - RTMODK: ID PROBLEM')
      ENDIF
      IF (ICOEF == 0) THEN
        IFAIL = 999
        CALL ABOR1('TOVSCODE - RTMODK: ICOEF PROBLEM')
      ENDIF

      CALL RTTOVBK(GAV,GSAV,GSSV,GCV,PAV,PSAV,PSSV,PCV,
     *   KNPF,KLENPF,JPRTAV,JPRTSAV,JPRTSSV,JPRTCV,PPRES,
     *   PANGL,PANGA,PANGS,PANGSA,PGRODY,KSURF,KNCHPF,KCHID,
     *   KPFID,GEMIS,PEMIS,PRAD,PTB,ICOEF,2,ISERIES,ISATID,
     *   ISUBTYPE,RTFAIL)

      IF (RTFAIL(ICOEF) > 9 )IFAILPRF = 887
      IF (RTFAIL(ICOEF) > 19 )IFAILPRF = 888

! End of Routine
! --------------

      RETURN
      END SUBROUTINE RTMODK
