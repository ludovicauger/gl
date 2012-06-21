SUBROUTINE SPROTL(KULOUT,KFIELD,KFLDSUR,&
                  &KNSMAX,KASM0,KN,KSPEC2,PC,PS,PSPECI,PSPECF)
#ifdef DOC

!**** *SPROTL* - Longitude rotation of spectral arrays
!                for each wave number KN.

!     Purpose.
!     --------

!**   Interface.
!     ----------
!         *CALL* SPROTL(KULOUT,KFIELD,KFLDSUR,
!                       KNSMAX,KASM0,KN,
!                       PC,PS,PSPECI,PSPECF)

!        Explicit arguments :
!        --------------------

!      KULOUT      - Output logical unit.                             (INPUT)
!      KFIELD      - Number of fields to be transformed.              (INPUT)
!      KFLDSUR     - Odd number above KFIELD for dimensioning.        (INPUT)
!      KNSMAX      - Troncature.                                      (INPUT)
!      KASM0       - KASM0    : Index of the coefficient              (INPUT)
!                    corresponding to the wave number (m=JM,n=JM)
!      KN          - Wave number.                                     (INPUT)
!      PC,PS       - COS(m*longitude), sin(m*longitude).              (INPUT)
!      PSPECI      - Fields before rotation.                          (INPUT)

!      PSPECF      - Fields after rotation.                           (OUTPUT)


!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals:
!     ----------
!        Calls LFILEC, MXMAOP.
!        Called by SPOLTS.

!     Reference.
!     ----------
!        ARPEGE/IFS note number 19 (in French).

!     Author.
!     -------
!        K. YESSAD. (METEO-FRANCE/CNRM/GMAP)

!     Modifications.
!     --------------
!        Original : FEBRUARY 1991
!        Modification (english comments, cleaning) by K. YESSAD: APRIL 1993.
!        Modified by L. Isaksen 95-06-06 : Reordering of spectral arrays
!     ------------------------------------------------------------------
#endif

!     INPUT:

#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFIELD
INTEGER_M :: KFLDSUR
INTEGER_M :: KN
INTEGER_M :: KNSMAX
INTEGER_M :: KSPEC2
INTEGER_M :: KULOUT

INTEGER_M :: KASM0(0:KNSMAX)
REAL_B :: PC(KNSMAX),PS(KNSMAX)
REAL_B :: PSPECI(KFLDSUR,KSPEC2)
!     OUTPUT:
REAL_B :: PSPECF(KFLDSUR,KSPEC2)

!     LOCAL INTEGER SCALARS
INTEGER_M :: INDM, INDP, JFIELD, JM



DO JFIELD=1,KFIELD
  PSPECF(JFIELD,KASM0(0)+KN*2)=PSPECI(JFIELD,KASM0(0)+KN*2)
  IF (KN > 0) THEN
!DIR$ IVDEP
!OCL NOVREC
    DO JM=1,KN
      INDM=KASM0(JM)+(KN-JM)*2+1
      INDP=KASM0(JM)+(KN-JM)*2
      PSPECF(JFIELD,INDP)=&
       &PSPECI(JFIELD,INDP)*PC(JM)-PSPECI(JFIELD,INDM)*PS(JM)
      PSPECF(JFIELD,INDM)=&
       &PSPECI(JFIELD,INDP)*PS(JM)+PSPECI(JFIELD,INDM)*PC(JM)
    ENDDO
  ENDIF
ENDDO

RETURN
END SUBROUTINE SPROTL



