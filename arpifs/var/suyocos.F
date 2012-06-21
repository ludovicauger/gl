      SUBROUTINE SUYOCOS

!**** *SUYOCOS*   - Routine to initialize COMMON YOMCOS

!     Purpose.
!     --------
!           Initialize COMMON/YOMCOS/
!**   Interface.
!     ----------
!        *CALL* *SUYOCOS; CALLED FROM SU0YOMA

!     Method.
!     -------
!        See documentation

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        D. VASILJEVIC AND B. HECKLEY       *ECMWF*

!     Modifications.
!     --------------
!        Original : 90-03-16
!        Modified by D. Vasiljevic: 90-11-21
!        Modified by W. HECKLEY   : 91-02-20
!        Modified by J.N Thepaut  : 91-02-15
!        Modified by F. Veerse    : 97-12-10 Setup for LGUESS=.F.
!     ------------------------------------------------------------------

      USE YOMCOS   , ONLY : NGMCOS   ,NJSPACE  ,NGSJCPNT ,NGSJGPNT ,
     &            NGSJOPNT ,NGSVRPNT ,NGSDVPNT ,NGSTTPNT ,NGSQQPNT ,
     &            NGSPSPNT ,NGSUUPNT ,NGSVVPNT ,NGSX1PNT ,NGSX2PNT ,
     &            NGSX3PNT
      USE YOMCT0   , ONLY : LGUESS

      IMPLICIT LOGICAL(L)
#include "namcos.h"

!      -----------------------------------------------------------

!*       1.    DEFINE J(C,G,O) POINTERS
!              ------------------------

      NGSJCPNT = 1
      NGSJGPNT = 2
      NGSJOPNT = 3
!      -----------------------------------------------------------

!*       2.    DEFINE VARIABLE (U,V,T,....) POINTERS
!              -------------------------------------

      NGSVRPNT = 1
      NGSDVPNT = 2
      NGSTTPNT = 3
      NGSQQPNT = 4
      NGSPSPNT = 5
      NGSUUPNT = 6
      NGSVVPNT = 7
      NGSX1PNT = 8
      NGSX2PNT = 9
      NGSX3PNT =10
!      -----------------------------------------------------------

!*       3.    SPACE POINTERS
!              --------------

      NJSPACE  ( 1) =  0
      NJSPACE  ( 2) =  1
      NJSPACE  ( 3) =  2
      NJSPACE  ( 4) =  3
      NJSPACE  ( 5) =  0
      NJSPACE  ( 6) =  0
      NJSPACE  ( 7) =  0
      NJSPACE  ( 8) =  0
      NJSPACE  ( 9) =  0
      NJSPACE  (10) =  0

!      -----------------------------------------------------------

!*       4.    SET UP CONTROL ARRAY NGMCOS
!              ---------------------------


!*       4.1   JC NGMCOS ENTRIES

      NGMCOS  (NGSJCPNT,NGSVRPNT) = NJSPACE  ( 3)
      NGMCOS  (NGSJCPNT,NGSDVPNT) = NJSPACE  ( 3)
      NGMCOS  (NGSJCPNT,NGSTTPNT) = NJSPACE  ( 3)
      NGMCOS  (NGSJCPNT,NGSQQPNT) = NJSPACE  ( 1)
      NGMCOS  (NGSJCPNT,NGSPSPNT) = NJSPACE  ( 3)
      NGMCOS  (NGSJCPNT,NGSUUPNT) = NJSPACE  ( 1)
      NGMCOS  (NGSJCPNT,NGSVVPNT) = NJSPACE  ( 1)
      NGMCOS  (NGSJCPNT,NGSX1PNT) = NJSPACE  ( 1)
      NGMCOS  (NGSJCPNT,NGSX2PNT) = NJSPACE  ( 1)
      NGMCOS  (NGSJCPNT,NGSX3PNT) = NJSPACE  ( 1)

!*       4.2   JG NGMCOS ENTRIES

      IF (LGUESS) THEN
        NGMCOS  (NGSJGPNT,NGSVRPNT) = NJSPACE  ( 3)
        NGMCOS  (NGSJGPNT,NGSDVPNT) = NJSPACE  ( 3)
        NGMCOS  (NGSJGPNT,NGSTTPNT) = NJSPACE  ( 3)
        NGMCOS  (NGSJGPNT,NGSQQPNT) = NJSPACE  ( 3)
        NGMCOS  (NGSJGPNT,NGSPSPNT) = NJSPACE  ( 3)
      ELSE
        NGMCOS  (NGSJGPNT,NGSVRPNT) = NJSPACE  ( 1)
        NGMCOS  (NGSJGPNT,NGSDVPNT) = NJSPACE  ( 1)
        NGMCOS  (NGSJGPNT,NGSTTPNT) = NJSPACE  ( 1)
        NGMCOS  (NGSJGPNT,NGSQQPNT) = NJSPACE  ( 1)
        NGMCOS  (NGSJGPNT,NGSPSPNT) = NJSPACE  ( 1)
      ENDIF
      NGMCOS  (NGSJGPNT,NGSUUPNT) = NJSPACE  ( 1)
      NGMCOS  (NGSJGPNT,NGSVVPNT) = NJSPACE  ( 1)
      NGMCOS  (NGSJGPNT,NGSX1PNT) = NJSPACE  ( 1)
      NGMCOS  (NGSJGPNT,NGSX2PNT) = NJSPACE  ( 1)
      NGMCOS  (NGSJGPNT,NGSX3PNT) = NJSPACE  ( 1)

!*       4.3   JO NGMCOS ENTRIES

      NGMCOS  (NGSJOPNT,NGSVRPNT) = NJSPACE  ( 1)
      NGMCOS  (NGSJOPNT,NGSDVPNT) = NJSPACE  ( 1)
      NGMCOS  (NGSJOPNT,NGSTTPNT) = NJSPACE  ( 2)
      NGMCOS  (NGSJOPNT,NGSQQPNT) = NJSPACE  ( 2)
      NGMCOS  (NGSJOPNT,NGSPSPNT) = NJSPACE  ( 2)
      NGMCOS  (NGSJOPNT,NGSUUPNT) = NJSPACE  ( 2)
      NGMCOS  (NGSJOPNT,NGSVVPNT) = NJSPACE  ( 2)
      NGMCOS  (NGSJOPNT,NGSX1PNT) = NJSPACE  ( 1)
      NGMCOS  (NGSJOPNT,NGSX2PNT) = NJSPACE  ( 1)
      NGMCOS  (NGSJOPNT,NGSX3PNT) = NJSPACE  ( 1)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUYOCOS
