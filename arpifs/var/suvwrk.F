      SUBROUTINE SUVWRK(KULOUT)

!**** *SURWRK*   - Routine to initialize path names for trajectory
!                -                              and for cma files
!     Purpose.
!     --------
!           Initialize path names
!**   Interface.
!     ----------
!        *CALL* *SUVWRK(KULOUT) (from SU0YOMA)

!        Explicit arguments :
!        --------------------
!        KULOUT : Logical unit for the output

!        Implicit arguments :
!        --------------------
!        COMMON YOMVWRK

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
!        Jean-Noel Thepaut *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-07-13
!        Modified by R. EL Khatib : 93-04-02 Set-up defaults controled by LECMWF
!        Modified by F. Rabier    : 98-01-06 change default value for NPCKFTR
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULNAM
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMVWRK  , ONLY : CFVWRK   ,CFVCMA   ,NPCKFTR  ,NEXPBTR  ,
     &            LURWRK

      IMPLICIT LOGICAL(L)
#include "namvwrk.h"
!      ----------------------------------------------------------------

!*       1.    SET DEFAULT VALUES.
!              -------------------


!        1.1 Set implicit default values

      CFVWRK='.'
      CFVCMA=' '
      NEXPBTR=6

!        1.2 Modify default values according to LECMWF


      IF (LECMWF) THEN
        LURWRK=.TRUE.
        NPCKFTR=1
      ELSE
        LURWRK=.FALSE.
        NPCKFTR=1
      ENDIF

!      ----------------------------------------------------------------

!*       2.    Modifies default values.
!              ------------------------


      CALL POSNAM(NULNAM,'NAMVWRK')
      READ(NULNAM,NAMVWRK)
!      ----------------------------------------------------------------

!*       3.    Second check on the use of SSD.
!              (and possibly modify the namelist values)
!              -----------------------------------------

      IF(.NOT.LURWRK) THEN
        CFVWRK='.'
        CFVCMA=' '
      ENDIF
      NPCKFTR=MIN(4,NPCKFTR)
!      ----------------------------------------------------------------

!*       4.    Print final values.
!              -------------------

      WRITE(UNIT=KULOUT,FMT='('' COMMON YOMVWRK '')')
      WRITE(UNIT=KULOUT,FMT='('' LURWRK = '',L2)') LURWRK
      WRITE(UNIT=KULOUT,FMT='('' CFVWRK = '',A25,'' CFVCMA = '',
     & A25)') CFVWRK,CFVCMA
      WRITE(UNIT=KULOUT,FMT='('' NPCKFTR ='',I2,'' NEXPBTR= '',
     & I2)') NPCKFTR,NEXPBTR

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUVWRK

