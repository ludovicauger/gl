      SUBROUTINE SURIP(KULOUT)


      USE YOMARG   , ONLY : NARGS    ,NUDATE   ,NUSSSS
      USE YOMLUN   , ONLY : NULNAM
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS   ,NSTADD   ,NSTASS   ,
     &            RTIMST   ,RSTATI   ,RTIMTR   ,RHGMT    ,REQTIM   ,
     &            RSOVR    ,RDEASO   ,RDECLI   ,RWSOVR   ,RIP0     ,
     &            RCODEC   ,RSIDEC   ,RCOVSR   ,RSIVSR   ,RDTSA    ,
     &            RDTSA2   ,RDTS62   ,RDTS22   ,RTDT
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
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)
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
      IF (NARGS.EQ.0.AND..NOT.LFPART2) THEN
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
      RSTATI=0.
!* RTIMST AND RTIMTR ARE INITIALIZED IN SUCST
      RTIMST=0.
      RTIMTR=0.
!* ALL THOSE VARIABLES ARE UPDATED BY UPDTIM
      RHGMT=0.
      REQTIM=0.
      RSOVR=0.
      RDEASO=0.
      RDECLI=0.
      RWSOVR=0.
      RIP0=0.
      RCODEC=0.
      RSIDEC=0.
      RCOVSR=0.
      RSIVSR=0.

      RDTSA=0.
      RDTSA2=0.
      RDTS62=0.
      RDTS22=0.

      RTDT=0.

!      ----------------------------------------------------------------

!*       2.    PRINT PART OF YOMRIP.
!              ---------------------

      WRITE(UNIT=KULOUT,FMT='('' NINDAT='',I10,'' NSSSSS='',I6)')
     & NINDAT,NSSSSS

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SURIP
