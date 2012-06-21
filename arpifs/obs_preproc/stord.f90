      SUBROUTINE STORD(PREPORT,KRLN,LDLOCAL,KRPOINT)

!**** SUBROUTINE STORD - STORE DATUM POINTERS INTO LEVEL TABLES

!          HEIKKI JARVINEN   ECMWF          15/MAR/1995

!*    PURPOSE
!     -------

!        STORE DATUM POINTERS INTO LEVEL TABLES

!*    INTERFACE
!     ---------

!     ***CALL STORD(PREPORT,KRLN,LDLOCAL,KRPOINT)
!     WHERE PREPORT = THE REPORT IN AN REAL ARRAY
!           KRLN    = REPORT LENGTH
!           LDLOCAL = .TRUE.  IF THE REPORT IF FROM THE LOCAL CMA
!                     .FALSE. IF THE REPORT IS FROM ANOTHER PE
!           KRPOINT = POINTER TO THE LOCAL CMA (IF RELEVANT)

!        STORD IS CALLED BY SUBROUTINE REDUN

!*    EXTERNALS
!     ---------

!        FINDL - FIND THE CLOSEST STD-STORD
!        UPDTA - UPDATE TABLES AND POINTERS

!**   MODIFICATIONS
!     -------------
!        H. Jarvinen 12 Dec 1996 : A modified subroutine call
!     ------------------------------------------------------------------


      USE YOMCMHDR , ONLY : NCMHLN   ,NCMBLN   ,NCMNLV
      USE YOMCMBDY , ONLY : NCMVNM   ,NCMVCO   ,NCMPPP
      USE YOMLUN   , ONLY : NULERR

      IMPLICIT LOGICAL(L)



      REAL PREPORT(KRLN)
      INTEGER IDSTA(4)

#include "fcobs.h"
!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------
!*
!     ------------------------------------------------------------------

!        2.       LOOP OVER THE REPORT, DATUM BY DATUM
!                 ------------------------------------

      INLV = INTREA(PREPORT(NCMNLV))
      IPOS = INTREA(PREPORT(NCMHLN))
      IBLN = INTREA(PREPORT(NCMBLN))
      DO JNLV = 1, INLV
        ILEV = IPOS+(JNLV-1)*IBLN
!*
!           2.1  CHECK THE DATUM STATUS

        CALL GEDSTA(PREPORT,KRLN,JNLV,ICOUNT,IDSTA)
        IF(IDSTA(2).EQ.1 .OR. IDSTA(3).EQ.1 .OR. IDSTA(4).EQ.1) THEN
          CYCLE
        ENDIF
!*
!           2.2  FIND REPORT VERTICAL CO-ORDINATE

        ICMVNM = INTREA(PREPORT(ILEV+NCMVNM))
        ICMVCO = INTREA(PREPORT(ILEV+NCMVCO))
        ZCMPPP = PREPORT(ILEV+NCMPPP)
        IF(ICMVCO.EQ.2) THEN
          WRITE(NULERR,'('' ERROR IN STORD-ICMVCO.EQ.2 '')')
          CALL ABOR1('STORD: ICMVCO.EQ.2 ')
        ENDIF
!*
!           2.3  FIND THE CLOSEST STANDARD LEVEL AND DISTANCE TO IT

        CALL FINDL(ZCMPPP,ISTDLE,ZDIFF)
!*
!           2.4  UPDATE VARIABLE COUNTERS AND POINTER TABLES

        IDAT = KRPOINT + ILEV
        CALL UPDTA(ICMVNM,KRPOINT,IDAT,ISTDLE,ZDIFF,LDLOCAL)
!*
!           2.5  CLOSE THE LOOP OVER THE REPORT

      ENDDO
!*
!     ------------------------------------------------------------------

!        3.       RETURN
!                 ------
      RETURN
      END SUBROUTINE STORD
