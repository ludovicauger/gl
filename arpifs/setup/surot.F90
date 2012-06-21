SUBROUTINE SUROT(KNSMIN,KNSMAX,KULROT,KULOUT,PLATI,CDNOM &
                 &,LDIMST,KNIMES,KFACTM)

#ifdef DOC

!**** *SUROT* - Computation of rotation (tilting) matrices.

!      Purpose.
!      --------
!               Rotation matrices for ARPEGE/IFS transformation (tilting)
!               are computed.
!**    Interface.
!      ----------
!         *CALL *SUROT*

!      Explicit arguments:
!      -------------------
!            KNSMIN - Lower wave number.                          (input)
!            KNSMAX - Upper wave number.                          (input)
!            KULROT - Logical unit for rotation matrices.         (input)
!            KULOUT - Output logical unit.                        (input)
!            PLATI  - Latitude of the stretching pole.            (input)
!            CDNOM  - Name of the logical unit KULROT.            (input)
!            LDIMST - Option of statistics prints when closing
!                      the file containing rotation matrices.     (input)
!            KNIMES - Mail level for this file.                   (input)
!            KFACTM - Multiplication factor for this file.        (input)

!      Implicit arguments:
!      -------------------

!      Method.
!      -------

!      References.
!      -----------
!        Note de travail ARPEGE/IFS nr 19 (in French).

!      External.
!      ---------
!         Calls SUPLIS,ROTAT,LFIAFM,LFIOUV,LFIFER.
!         Called by SU0YOMB.

!      Author.
!      -------
!         Michel Rochas, DMN.

!      Modifications.
!      --------------
!         Original : 91-02-18.
!         D. Giard : 92-12-08 : options (when opening files).
!         K. YESSAD: 93-05-11 : cleaning, comments put into English.
!         K. YESSAD: 93-07-30 : use call to SUPLIS to compute Legendre
!                               polynomials.
!      R. El Khatib: 97-12-03 : portability of LFI

!     ------------------------------------------------------------------
#endif


#include "tsmbkind.h"
#include "hugekind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFACTM
INTEGER_M :: KNIMES
INTEGER_M :: KNSMAX
INTEGER_M :: KNSMIN
INTEGER_M :: KULOUT
INTEGER_M :: KULROT

!     DUMMY LOGICAL SCALARS
LOGICAL LDIMST

!     DUMMY REAL SCALARS
REAL_B :: PLATI


CHARACTER*7 CDNOM
REAL_H :: DLPNM(0:KNSMAX,0:KNSMAX)
REAL_H :: DLA(0:KNSMAX),DLI(0:KNSMAX)
REAL_H :: DLSINTA(1),DLCOSTA,DLUCOST

INTEGER_M, PARAMETER :: JPKD=KIND(DLPNM)

!     LOCAL INTEGER SCALARS
INTEGER_M :: INAR, INARI, IRP, JN

!     LOCAL REAL SCALARS
REAL_B :: ZPNM(1)


!     ------------------------------------------------------------------

!*       1. Initialisations.
!           ----------------

IRP=0
INARI=0

DLSINTA(1)=SIN(REAL(PLATI,JPKD))
DLCOSTA=COS(REAL(PLATI,JPKD))
DLUCOST=_ONE_/DLCOSTA

!*       2. PNM computation (for troncature KNSMAX).
!           ----------------------------------------

CALL SUPLIS(1,KNSMAX,1,DLSINTA,.FALSE.,ZPNM,DLPNM,DLA,DLI)

!        3. LFI file (containing matrices) opening.
!           ---------------------------------------

INAR=2*KNSMAX
CALL LFIAFM(IRP,KULROT,KFACTM)
CALL LFIOUV(IRP,KULROT,.TRUE.,CDNOM,'UNKNOWN',.TRUE.,&
            &LDIMST,KNIMES,INAR,INARI)

!     Auto-documentation :
CALL LFIINTECR(IRP,KULROT,'NSMIN',KNSMIN,1)
CALL LFIINTECR(IRP,KULROT,'NSMAX',KNSMAX,1)
CALL LFIECR(IRP,KULROT,'RMUCEN',SIN(PLATI),1)

!*       4. Main loop on total wave number.
!           -------------------------------

DO JN=1,KNSMAX
  CALL ROTAT(KNSMIN,KNSMAX,KULROT,KULOUT,JN,DLPNM,DLA,DLI,DLUCOST,DLSINTA(1))
ENDDO

!*       5. LFI file closing.
!           -----------------

CALL LFIFER(IRP,KULROT,'UNKNOWN')

RETURN
END SUBROUTINE SUROT



