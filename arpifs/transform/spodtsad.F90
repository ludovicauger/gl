SUBROUTINE SPODTSAD(KULDICO,LDOPEN,KULOUT,KFIELD,KFLDSUR,&
                    &KNSMAX,KASM0,KSPEC2,KNCMAX,KACM0,KCPEC2,&
                    &KDIR,PSPECS,PSPECC)
#ifdef DOC

!**** *SPODTSAD* - Organisation of dilatations in spectral space, for
!                  each zonal wave number JM: adjoint. Reading of dilatation
!                  matrices is made on a LFI file.

!     Purpose.
!     --------

!**   Interface.
!     ----------
!         *CALL* SPODTSAD(KULDICO,LDOPEN,KULOUT,KFIELD,KFLDSUR,
!                         KNSMAX,KASM0,KSPEC2,KNCMAX,KACM0,KCPEC2,
!                         KDIR,PSPECS,PSPECC)

!        Explicit arguments :
!        --------------------

!      KULDICO     - Logical unit number where dilatation matrices    (INPUT)
!                    are stored.
!      LDOPEN      - if .F., matrix files are to be opened and closed (INPUT)
!      KULOUT      - Output logical unit.                             (INPUT)
!      KFIELD      - Number of spectral fields to be transformed.     (INPUT)
!      KFLDSUR     - Odd number above KFIELD for dimensioning.        (INPUT)
!      KNSMAX      - Smaller troncature.                              (INPUT)
!      KASM0       - KASM0(JM): index of the coefficient              (INPUT)
!                    corresponding to the wave number (m=JM,n=JM)
!                    for the smaller troncature.
!      KSPEC2      - Dimension for the spectral array PSPECS.         (INPUT)
!      KNCMAX      - Larger troncature.                               (INPUT)
!      KACM0       - KACM0(JM): index of the coefficient              (INPUT)
!                    corresponding to the wave number (m=JM,n=JM)
!                    for the larger troncature.
!      KCPEC2      - Dimension for the spectral array PSPECC.         (INPUT)
!      KDIR        - KDIR=1:  Adjoint of dilatation.                  (INPUT)
!                    KDIR=-1: Adjoint of contraction.

!      IF KDIR = 1:

!      PSPECC      - Fields before adjoint of dilatation.             (INPUT)
!      PSPECS      - Fields after adjoint of dilatation.              (OUTPUT)

!      IF KDIR = -1:

!      PSPECS      - Fields before adjoint of contraction.            (INPUT)
!      PSPECC      - Fields after adjoint of contraction.             (OUTPUT)

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals:
!     ----------
!       Calls LFIOUV, SPDICOAD, LFIFER.
!       Called by TRAGEOAD.

!     Reference.
!     ----------
!        ARPEGE/IFS note number 19 (in French).

!     Author.
!     -------
!        K. YESSAD. (METEO-FRANCE/CNRM/GMAP)

!     Modifications.
!     --------------
!        Original : APRIL 1993.
!        Modification by D. Giard : July 1994
!         (matrix files opened/closed earlier/later or not : LDOPEN)
!        Modified by L. Isaksen 95-06-06 : Reordering of spectral arrays
!     ------------------------------------------------------------------
#endif

!     INPUT:

#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KCPEC2
INTEGER_M :: KDIR
INTEGER_M :: KFIELD
INTEGER_M :: KFLDSUR
INTEGER_M :: KNCMAX
INTEGER_M :: KNSMAX
INTEGER_M :: KSPEC2
INTEGER_M :: KULDICO
INTEGER_M :: KULOUT

LOGICAL LDOPEN
INTEGER_M :: KASM0(0:KNSMAX),KACM0(0:KNCMAX)
!     INPUT/OUTPUT:
REAL_B :: PSPECS(KFLDSUR,KSPEC2),PSPECC(KFLDSUR,KCPEC2)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ICMXSUR, INAR, INARI, IRP, ISMXSUR, JM


IRP=0
INARI=0

!        1.    DUMMY ARGUMENTS CHECKING.
!        -------------------------------

!     * KFLDSUR:
IF (KFLDSUR < KFIELD) THEN
  WRITE (KULOUT,'(A)')&
   &' FATAL  : KFLDSUR MUST BE GREATER OR EQUAL THAN KFIELD.'
  CALL ABOR1('SPODTSAD: ABOR1 CALLED')
ELSEIF (MOD(KFLDSUR,2) == 0) THEN
  WRITE (KULOUT,'(A)')&
   &' WARNING: KFLDSUR=ODD NUMBER WOULD BE BETTER FOR OPTIMIZATION.'
ENDIF
!     * KNSMAX,KNCMAX:
IF (KNCMAX < KNSMAX) THEN
  WRITE (KULOUT,'(A)')&
   &' FATAL  : KNCMAX MUST BE GREATER OR EQUAL THAN KNSMAX.'
  CALL ABOR1('SPODTSAD: ABOR1 CALLED')
ENDIF
!     * KDIR:
IF (IABS(KDIR) /= 1) THEN
  WRITE (KULOUT,'(A)')' FATAL  : KDIR MUST BE EQUAL TO 1 OR -1.'
  CALL ABOR1('SPODTSAD: ABOR1 CALLED')
ENDIF


!        2.    DILATATIONS OR CONTRACTIONS.
!        ----------------------------------

ISMXSUR=KNSMAX+1+MOD(KNSMAX,2)
ICMXSUR=KNCMAX+1+MOD(KNCMAX,2)
INAR=KNSMAX+1

IF (LDOPEN) THEN
  CALL LFIPOS(IRP,KULDICO)
ELSEIF (KDIR == 1) THEN
  CALL LFIOUV(IRP,KULDICO,.TRUE.,'MATDILA','UNKNOWN',.TRUE.,&
   &.FALSE.,1,INAR,INARI)
ELSEIF (KDIR == -1) THEN
  CALL LFIOUV(IRP,KULDICO,.TRUE.,'MATCONT','UNKNOWN',.TRUE.,&
   &.FALSE.,1,INAR,INARI)
ENDIF

DO JM=0,KNSMAX
  CALL SPDICOAD(KULDICO,KULOUT,KFIELD,KFLDSUR,&
   &KNSMAX,ISMXSUR,KASM0,KSPEC2,&
   &KNCMAX,ICMXSUR,KACM0,KCPEC2,&
   &JM,KDIR,PSPECS,PSPECC)
ENDDO

IF (.NOT.LDOPEN) CALL LFIFER(IRP,KULDICO,'UNKNOWN')

RETURN
END SUBROUTINE SPODTSAD



