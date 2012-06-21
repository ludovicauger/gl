SUBROUTINE PPGRADSCA(KDIM1,KDIM2,KDIM3 &
                    &,KV,KOBS,KCOUNT,KU,PGRA,PGRA2 &
                    &,PDEP,POM1DEP,PSTDEV)

!**** PPGRADSCA - GRADIENT WITH RESPECT TO POST-PROCESSED SCAT

!     E. ANDERSSON           ECMWF           96-01-31
!     Copied from SCAT-code developed by Hoffman, Stoffelen & Gaffard

!     PURPOSE
!     -------

!        TO EVLUATE THE GRADIENT WITH RESPECT TO SCAT DATA.

!**   INTERFACE
!     ---------

!        CALL PPGRADSCA(KDIM1,KDIM2,KDIM3
!    S                 ,KV,KOBS,KCOUNT,KU,PGRA,PGRA2,POM1DEP,PSTDEV)

!        WHERE KDIM1  : FIRST DIMENSION
!              KDIM2  : SECOND DIMENSION
!              KDIM3  : THIRD DIMENSION
!              KV   : OFFSET TO SECOND SET OF DATA
!              KOBS   : A GIVEN OBSERVATION IN THE OBS. SET
!              KCOUNT : COUNTER FOR THE PARTICULAR OBS. PARAMETER
!              KU : A POINTER IN GRAD TABLE
!              PGRA   : GRAD TABLE
!              PGRA2  : GRAD TABLE OF SECOND SET OF DATA (IF KV.NE.0)
!              PDEP   : ((OBS.-MODEL)/ST.DEV)
!              POM1DEP: (O-1)*((OBS.-MODEL)/ST.DEV)*QC-weight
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
!     971113 F. Veerse Correction of KCOUNT dimension

!     ------------------------------------------------------------------




#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KDIM1
INTEGER_M :: KDIM2
INTEGER_M :: KDIM3
INTEGER_M :: KOBS
INTEGER_M :: KU
INTEGER_M :: KV



REAL_B :: PGRA   (KDIM1,KDIM2)&
    &,PGRA2  (KDIM1,KDIM2)&
    &,PDEP   (KDIM3)&
    &,POM1DEP(KDIM3)&
    &,PSTDEV (KDIM3)
INTEGER_M :: KCOUNT(KDIM1)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IP

!     LOCAL REAL SCALARS
REAL_B :: ZDJ1U, ZDJ1V, ZDJ2U, ZDJ2V, ZDPU, ZDPV, ZEU1,&
          &ZEU2, ZEV1, ZEV2, ZJ, ZJ1, ZJ1P, ZJ2, ZJ2P

!*
!     ------------------------------------------------------------------

!        1.       GRADIENT WITH RESPECT TO POST-PROCESSED VALUES
!                 ----------------------------------------------

IP=4
IF(KCOUNT(KOBS) /= 2) RETURN

ZEU1=PDEP(1+KU)
ZEU2=PDEP(2+KU)
ZEV1=PDEP(1+KV)
ZEV2=PDEP(2+KV)
ZJ1 = ZEU1*ZEU1 + ZEV1*ZEV1
ZJ2 = ZEU2*ZEU2 + ZEV2*ZEV2
ZJ1P= ZJ1**IP
ZJ2P= ZJ2**IP
ZJ=((ZJ1P*ZJ2P)/(ZJ1P+ZJ2P))

ZDJ1U=-_TWO_*ZJ1**(IP-1)*POM1DEP(1+KU)/PSTDEV(1+KU)
ZDJ1V=-_TWO_*ZJ1**(IP-1)*POM1DEP(1+KV)/PSTDEV(1+KV)
ZDJ2U=-_TWO_*ZJ2**(IP-1)*POM1DEP(2+KU)/PSTDEV(2+KU)
ZDJ2V=-_TWO_*ZJ2**(IP-1)*POM1DEP(2+KV)/PSTDEV(2+KV)

ZDPU=( (ZDJ1U*ZJ2P+ZJ1P*ZDJ2U)*(ZJ1P+ZJ2P)-&
      &(ZDJ1U+ZDJ2U)*(ZJ1P*ZJ2P) )/((ZJ1P+ZJ2P)**2)
ZDPV=( (ZDJ1V*ZJ2P+ZJ1P*ZDJ2V)*(ZJ1P+ZJ2P)-&
      &(ZDJ1V+ZDJ2V)*(ZJ1P*ZJ2P) )/((ZJ1P+ZJ2P)**2)
PGRA(KOBS,1) = ZJ**((_ONE_-IP)/IP) * ZDPU
PGRA2(KOBS,1)= ZJ**((_ONE_-IP)/IP) * ZDPV
! -- These will not be used
PGRA(KOBS,2) = _ZERO_
PGRA2(KOBS,2)= _ZERO_
!*
!     ------------------------------------------------------------------

!*       2.       RETURN
!                 ------

RETURN
END SUBROUTINE PPGRADSCA
