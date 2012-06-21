SUBROUTINE SURIP(KULOUT)


#include "tsmbkind.h"

USE YOMARG   , ONLY : NARGS    ,NUDATE   ,NUSSSS
USE YOMLUN   , ONLY : NULNAM
USE YOMRIP   , ONLY : NINDAT    ,NSSSSS   ,NSTADD   ,NSTASS   ,&
            &RTIMST   ,RSTATI   ,RTIMTR   ,RHGMT    ,REQTIM   ,&
            &RSOVR    ,RDEASO   ,RDECLI   ,RWSOVR   ,RIP0     ,&
            &RCODEC   ,RSIDEC   ,RCOVSR   ,RSIVSR   ,RDTSA    ,&
            &RDTSA2   ,RDTS62   ,RDTS22   ,RTDT     ,&
            &RDECLU   ,RTMOLT   ,RIP0LU   ,RCODECLU ,RSIDECLU,RCOVSRLU,RSIVSRLU
USE YOMCST   , ONLY : RDAY
USE YOMCT0   , ONLY : LFPART2
USE YOMCT0B  , ONLY : LECMWF

#ifdef DOC

!**** *SURIP * - Routine to initialize the common YOMRIP

!     Purpose.
!     --------
!           Initialize and print the common YOMRIP

!**   Interface.
!     ----------
!        *CALL* *SURIP(KULOUT)

!        Explicit arguments :
!        --------------------
!        KULOUT : Logical unit of the output

!        Implicit arguments :
!        --------------------
!        COMMON YOMRIP
!        COMMON YOMARG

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
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        Modified DEC 1992 by K. YESSAD: changing RDTFLS2 into RTDT (=PTDT).
!        Modified by R. EL Khatib : 93-04-02 Set-up defaults controled by LECMWF
!        Modified by R. El Khatib  :93-05-06 Set-up through command line
!        Modified : 95-11-16 Ryad El Khatib (Fullpos LFPART2 without arguments)
!        Modified : 99-04-19 J.M. Piriou (Moon radiation).
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KULOUT


#include "namrip.h"
#include "fcttim.h"
!     ------------------------------------------------------------------

!*       1.    Initialize YOMRIP.
!              ------------------


!        1.1 Set implicit default values

NINDAT=19880826
NSSSSS=43200

!        1.2 Modify default values according to LECMWF


IF (LECMWF) THEN
ELSE
ENDIF

!*       1.3   READ NAMELIST.
IF (NARGS == 0.AND..NOT.LFPART2) THEN
  CALL POSNAM(NULNAM,'NAMRIP')
  READ(NULNAM,NAMRIP)

!*       1.4   OVERWRITE NAMELIST WITH COMMAND LINE ARGUMENTS
ELSE
  NINDAT=NUDATE
  NSSSSS=NUSSSS
ENDIF

!*       1.5   SET REST OF COMMON TO 0
NSTADD=0
NSTASS=0
RSTATI=_ZERO_
!* RTIMST AND RTIMTR ARE INITIALIZED IN SUCST
RTIMST=_ZERO_
RTIMTR=_ZERO_
!* ALL THOSE VARIABLES ARE UPDATED BY UPDTIM
RHGMT=_ZERO_
REQTIM=_ZERO_
RSOVR=_ZERO_
RDEASO=_ZERO_
RDECLI=_ZERO_
RWSOVR=_ZERO_
RIP0=_ZERO_
RCODEC=_ZERO_
RSIDEC=_ZERO_
RCOVSR=_ZERO_
RSIVSR=_ZERO_

RDECLU=_ZERO_
RTMOLT=_ZERO_
RIP0LU=_ZERO_
RCODECLU=_ZERO_
RSIDECLU=_ZERO_
RCOVSRLU=_ZERO_
RSIVSRLU=_ZERO_

RDTSA=_ZERO_
RDTSA2=_ZERO_
RDTS62=_ZERO_
RDTS22=_ZERO_

RTDT=_ZERO_

!      ----------------------------------------------------------------

!*       2.    PRINT PART OF YOMRIP.
!              ---------------------

WRITE(UNIT=KULOUT,FMT='('' NINDAT='',I10,'' NSSSSS='',I6)')NINDAT,NSSSSS

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SURIP
