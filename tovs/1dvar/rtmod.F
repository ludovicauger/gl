       SUBROUTINE RTMOD(PROF,NCHAN,KCHAN,ISERIES,ISATID,
     * ISUBTYPE,TB,BCOR,IFAIL)   

! ROUTINE.
! --------
!     RTMOD 

! PURPOSE.
! --------
!     ROUTINE CALLED BY ADVAR TO SIMPLIFY INTERFACE TO RTTOV 
!     FORWARD MODEL (WHEN MANY PARAMETERS ARE FIXED)             

! INTERFACE.
! ----------
!     CALL RTMOD(PROF,NCHAN,KCHAN,ISERIES,ISATID,ISUBTYPE,TB,BCOR,IFAIL)

! INPUT.
! ------
!   PROF     - input RTTOV profile vector                           
!   NCHAN    - number of TOVS channels to be processed
!   KCHAN    - indices of TOVS channels 
!   ISERIES  - index of satellite series in available list
!   ISATID   - index of satellite id in available list
!   ISUBTYPE - index of satellite subtype in available list 

! OUTPUT.
! -------
!   TB     - array of computed brightness temperatures   
!   BCOR   - array of computed bias corrections
!   IFAIL  - Error code for bad sat id set to 999 if problem      

! EXTERNALS.
! ----------
!       RTTOV - TOVS forward model                     

! AUTHOR.
! -------
! Tony McNally (July 95)
! Converted to F90 Brett Harris (Jun 97)
! Rose Munro (July 97) Modified to include multiple satellite series and subtypes 

#include "param_1dvar.h"

!  Dummy Variables

      REAL,    INTENT(IN)  :: PROF(JPTLNPF)
      INTEGER, INTENT(IN)  :: NCHAN
      INTEGER, INTENT(IN)  :: KCHAN(NCHAN)
      INTEGER, INTENT(IN)  :: ISERIES, ISATID, ISUBTYPE
      REAL,    INTENT(OUT) :: TB(NCHAN)
      REAL,    INTENT(OUT) :: BCOR(NCHAN)
      INTEGER, INTENT(OUT) :: IFAIL

!  Common Blocks

#include "comidsat.h"
#include "comauxrt.h"

!  Local Variables

      INTEGER :: SERIES, SATID, SUBTYPE 

      INTEGER :: KPFID(NCHAN)
      INTEGER :: KCHID(NCHAN)
      REAL    :: PRAD(NCHAN)

      INTEGER :: KNPF, KNCHPF, KLENPF, ID, ICOEF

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
      KLENPF = JPTLNPF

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

      CALL RTTOVB(PROF,KNPF,KLENPF,PANGL,PANGS,KSURF,KCHID,KPFID,
     *            KNCHPF,PRAD,TB,BCOR,ICOEF,ISERIES,ISATID,ISUBTYPE)

! End of Routine
! --------------

      RETURN
      END SUBROUTINE RTMOD
