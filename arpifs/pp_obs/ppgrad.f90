SUBROUTINE PPGRAD(KDIM1,KDIM2,KDIM3,KOBS,KCOUNT,KLOCPN,PGRA,POM1DEP,PSTDEV)

!**** PPGRAD - GRADIENT WITH RESPECT TO POST-PROCESSED VALUES

!     D. VASILJEVIC          ECMWF           91-01-03

!     PURPOSE
!     -------

!        TO EVLUATE THE GRADIENT WITH RESPECT TO POST-PROCESSED VALUES.

!**   INTERFACE
!     ---------

!        CALL PPGRAD(KDIM1,KDIM2,KDIM3
!    S              ,KOBS,KCOUNT,KLOCPN,PGRA,POM1DEP,PSTDEV)

!        WHERE KDIM1  : FIRST DIMENSION
!              KDIM2  : SECOND DIMENSION
!              KDIM3  : THIRD DIMENSION
!              KOBS   : A GIVEN OBSERVATION IN THE OBS. SET
!              KCOUNT : COUNTER FOR THE PARTICULAR OBS. PARAMETER
!              KLOCPN : A POINTER IN GRAD TABLE
!              PGRA   : GRAD TABLE
!              POM1DEP: (O-1)*((OBS.-MODEL)/ST.DEV)
!              PSTDEV : OBSERVATION ERROR


!**   METHOD
!     ------
!        The content of POM1DEP depends on two things:
!     Obs error correlation and VarQC.
!        Firstly, for most data it is simply (obs-fg)/sigma_o.
!     If correlation between data is taken into account, then
!     POM1DEP contains the same normalized departure, but now
!     multiplied by O-1.
!        If there is VARQC, then the effect of the QC is included in
!     POM1DEP (the array ZOM1DEPQC in the calling routines). The 
!     calculation of POM1DEP is done in the forward code for
!     efficiency, although it could be thought of as part of the
!     gradient (adjoint) calculations.


!**   MODIFICATIONS
!     -------------
!     951025 Erik Andersson      Introducing Variational QC
!     971113 Fabrice Veerse      Correction of KCOUNT dimension

!     ------------------------------------------------------------------




#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KDIM1
INTEGER_M :: KDIM2
INTEGER_M :: KDIM3
INTEGER_M :: KLOCPN
INTEGER_M :: KOBS


REAL_B :: PGRA   (KDIM1,KDIM2),POM1DEP(KDIM3),PSTDEV  (KDIM3)
INTEGER_M :: KCOUNT(KDIM1)

!     LOCAL INTEGER SCALARS
INTEGER_M :: J

!     LOCAL REAL SCALARS
REAL_B :: ZGRAN

!*
!     ------------------------------------------------------------------

!        1.       GRADIENT WITH RESPECT TO POST-PROCESSED VALUES
!                 ----------------------------------------------

DO J=1,KCOUNT(KOBS)
  ZGRAN=-_TWO_*POM1DEP(J+KLOCPN)/PSTDEV(J+KLOCPN)
  PGRA(KOBS,J)=ZGRAN
ENDDO
!*
!     ------------------------------------------------------------------

!        2.       RETURN
!                 ------

RETURN
END SUBROUTINE PPGRAD
