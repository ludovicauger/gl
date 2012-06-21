SUBROUTINE SRFWINC(&
  &KIDIA,KFDIA,KLON,KLEVS,&
  &KDHVWLS,KDHFWLS,&
  &PTMST,&
  &PWSAM1M,PWSADIF,PSAWGFL,PCFW,&
  &PWSA, PWFSD,&
  &LDLAND,&
  &PDHWLS)

!**** *SRFWINC* -  COMPUTES THE T+1 VALUES OF SOIL MOISTURE

!     P.VITERBO      E.C.M.W.F.      9/02/93
!     P.VITERBO      E.C.M.W.F.      17-05-2000
!        (Surface DDH for TILES)

!     PURPOSE.
!     --------

!          COMPUTES THE T+1 VALUES OF SOIL MOISTURE BASED ON THE VALUES
!     OBTAINED BY SOLVING THE SYSTEM OF EQUATIONS. IT SHOULD BE
!     PRECEDED BY A CALL TO *SRFWEXC* AND *SRFWDIF*.

!**   INTERFACE.
!     ----------

!          *SRFWINC* IS CALLED FROM *SRFMAIN*


!     PARAMETER   DESCRIPTION                                    UNITS
!     ---------   -----------                                    -----

!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*      START POINT
!    *KFDIA*      END POINT
!    *KLON*       NUMBER OF GRID POINTS PER PACKET
!    *KLEVS*      NUMBER OF SURFACE LAYERS
!    *KDHVWLS*    Number of variables for soil water budget
!    *KDHFWLS*    Number of fluxes for soil water budget

!     INPUT PARAMETERS (REAL):

!    *PTMST*      TIME STEP                                      S


!     INPUT PARAMETERS (LOGICAL):

!    *LDLAND*     LAND/SEA MASK (TRUE/FALSE)

!     INPUT PARAMETERS AT T-1 (REAL):

!    *PWSAM1M*    SCALED MULTI-LAYER SOIL MOISTURE               M
!    *PWSADIF*    (W *)                      DIVIDED BY ALFA     M
!    *PCFW*       MODIFIED DIFFUSIVITIES                         M


!     OUTPUT PARAMETERS (REAL):

!    *PWSA*       UNFILTERED VALUE AT T+1                        M
!    *PSAWGFL*    GRAVITY PART OF WATER FLUX (AT INPUT)
!                 DRAINAGE + WATER DIFFUSIVITY (OUTPUT)       KG/M**2/S
!                   (positive downwards, at layer bottom)
!    *PWFSD*      WATER FLUX BETWEEN LAYER 1 AND 2              M/S

!     OUTPUT PARAMETERS (DIAGNOSTIC):

!    *PDHWLS*     Diagnostic array for soil water (see module yomcdh)


!     METHOD.
!     -------

!     TRIVIAL.

!     EXTERNALS.
!     ----------

!          NONE.

!     REFERENCE.
!     ----------

!          SEE SOIL PROCESSES' PART OF THE MODEL'S DOCUMENTATION FOR
!     DETAILS ABOUT THE MATHEMATICS OF THIS ROUTINE.

!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCST   , ONLY : R
USE YOETHF   , ONLY : RHOH2O
USE YOESOIL  , ONLY : RSIMP    ,RDAW


!*         0.1    DECLARATION OF GLOBAL VARIABLES.
!                 ----------- -- ------ ----------



IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEVS
INTEGER_M :: KLON
INTEGER_M :: KDHVWLS,KDHFWLS

!     DUMMY REAL SCALARS
REAL_B :: PTMST

REAL_B :: PWSAM1M(KLON,KLEVS),PWSADIF(KLON,KLEVS)
REAL_B :: PSAWGFL(KLON,KLEVS),PCFW(KLON,KLEVS)
REAL_B :: PWSA(KLON,KLEVS),PWFSD(KLON)
REAL_B :: PDHWLS(KLON,KLEVS,KDHVWLS+KDHFWLS)
LOGICAL LDLAND(KLON)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JK, JL

!     LOCAL REAL SCALARS
REAL_B :: ZCONS, ZTPFAC2, ZTPFAC3


!     ------------------------------------------------------------------

!*         1.    SET UP SOME CONSTANTS.
!                --- -- ---- ----------


!     NUMERICAL CONSTANTS

ZTPFAC2=_ONE_/RSIMP
ZTPFAC3=ZTPFAC2-_ONE_

ZCONS=RHOH2O/PTMST

!*         2.    COMPUTE T+1 UNFILTERED VALUES
!                ------- --- ---------- ------

DO JK=1,KLEVS
  DO JL=KIDIA,KFDIA
    IF (LDLAND(JL)) THEN
      PWSA(JL,JK)=PWSADIF(JL,JK)-ZTPFAC3*PWSAM1M(JL,JK)

!     DIAGNOSTICS

      IF (JK < KLEVS) THEN
        PSAWGFL(JL,JK)=PSAWGFL(JL,JK)+ZCONS*PCFW(JL,JK)*&
         &(PWSADIF(JL,JK)-PWSADIF(JL,JK+1))/&
         &RDAW(1)
      ENDIF
    ELSE
      PWSA(JL,JK)=PWSAM1M(JL,JK)
      PSAWGFL(JL,JK)=_ZERO_
    ENDIF
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*         3.  CONTRIBUTION TO DIAGNOSTICS.
!              ------------ -- ------------


DO JL=KIDIA,KFDIA
  PWFSD(JL)=PSAWGFL(JL,1)/RHOH2O
ENDDO

!*         3a. DDH DIAGNOSTICS
!              ---------------

! Ground water flux (positive downwards)
PDHWLS(KIDIA:KFDIA,1:KLEVS-1,8)=PSAWGFL(KIDIA:KFDIA,1:KLEVS-1)
! Bottom water flux accounted as runoff (deep drainage); 
!    (negative values mean water lost by the layer)
PDHWLS(KIDIA:KFDIA,KLEVS,6)=PDHWLS(KIDIA:KFDIA,KLEVS,6)-&
 &                          PSAWGFL(KIDIA:KFDIA,KLEVS)


RETURN
END SUBROUTINE SRFWINC
