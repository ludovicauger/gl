SUBROUTINE TRAGEO(KULROTC,LDOPROT,KULDICO,LDOPDIL,KULOUT,LDMESSP,&
                  &KFIELD,KFLDSUR,KNSMAX,KASM0,KSPEC2,KUMTP,KNCMAX,&
                  &KACM0,KCPEC2,KUMCP,KMYMS,KSPORTS,KTYP,KDIR,&
                  &PRLOCEN,PRLOREC,PSPECS,PSPECC)
#ifdef DOC

!**** *TRAGEO* - Stretching and rotations in spectral space.
!                Transforms spectral fields of the work sphere (lower
!                  troncature KNSMAX) into spectral fields of the
!                  geographical sphere (upper troncature KNCMAX) if KDIR=1.
!                Transforms spectral fields of the geographical sphere (upper
!                  troncature KNCMAX) into spectral fields of the
!                  work sphere (lower troncature KNSMAX) if KDIR=-1.
!                Reading on dilatation/rotation matrices is made on a LFI file.

!     Purpose.
!     --------

!**   Interface.
!     ----------
!         *CALL* TRAGEO(KULROTC,LDOPROT,KULDICO,LDOPDIL,KULOUT,LDMESSP,
!                       KFIELD,KFLDSUR,KNSMAX,KASM0,KSPEC2,KUMTP,KNCMAX,
!                       KACM0,KCPEC2,KUMCP,KMYMS,KSPORTS,KTYP,KDIR,
!                       PRLOCEN,PRLOREC,PSPECS,PSPECC)

!        Explicit arguments :
!        --------------------

!      KULROTC     - Logical unit number for rotation.                (INPUT)
!      LDOPROT     - if .F., the file containing the rotation matrix
!                    is to be opened and closed                       (INPUT)
!      KULDICO     - Logical unit number for:                         (INPUT)
!                      * dilatation if KDIR=1
!                      * contraction if KDIR=-1
!      LDOPDIL     - if .F., the file containing the dilatation /
!                    contraction matrix is to be opened and closed    (INPUT)
!      KULOUT      - Output logical unit.                             (INPUT)
!      LDMESSP     - T. = distributed memory message passing version  (INPUT)
!                    used
!      KFIELD      - Number of spectral fields to be transformed.     (INPUT)
!      KFLDSUR     - Odd number above KFIELD for dimensioning.        (INPUT)
!      KNSMAX      - Smaller troncature (work sphere).                (INPUT)
!      KASM0       - KASM0(JM): index of the coefficient              (INPUT)
!                    corresponding to the wave number (m=JM,n=JM)
!                    for the smaller troncature.
!      KSPEC2      - Dimension for spectral array PSPECS.             (INPUT)
!      KUMTP       - Number of spectral waves handled by this         (INPUT)
!                    processor for KNSMAX
!      KNCMAX      - Larger troncature (geographical sphere).         (INPUT)
!      KACM0       - KACM0(JM): index of the coefficient              (INPUT)
!                    corresponding to the wave number (m=JM,n=JM)
!                    for the larger troncature.
!      KCPEC2      - Dimension for spectral array PSPECC.             (INPUT)
!      KUMCP       - Number of spectral waves handled by this         (INPUT)
!                    processor for KNCMAX
!      KMYMS       - actual wave numbers handled by this processor    (INPUT)
!      KSPORTS     - KSPORTS=1: with rotation.                        (INPUT)
!                    KSPORTS=0: without rotation.
!      KTYP        - KTYP=1: KFIELD is the first dimension of         (INPUT)
!                     the spectral arrays PSPECS and PSPECC.
!                    KTYP=2: KFIELD is the second dimension of
!                     the spectral arrays PSPECS and PSPECC.
!      KDIR        - KDIR=1 : Dilatation (RSTRET).                    (INPUT)
!                    KDIR=-1: Contraction.
!      PRLOCEN     - Geographical longitude of the stretching pole.   (INPUT)
!      PRLOREC     - Reference longitude on geographical sphere.      (INPUT)

!      IF KDIR = 1:

!      PSPECS      - Fields before dilatation.                        (INPUT)
!      PSPECC      - Fields after dilatation.                         (OUTPUT)

!      IF KDIR = -1:

!      PSPECC      - Fields before contraction.                       (INPUT)
!      PSPECS      - Fields after contraction.                        (OUTPUT)

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------
!       Calls SPORTS,SPOLTS,SPODTS.
!       Called by SUSPECB, MO3DPRJ, NNMI2 and NNMI2TL.

!     Reference.
!     ----------
!        ARPEGE/IFS note number 19 (in French).

!     Author.
!     -------
!        K. YESSAD. (METEO-FRANCE/CNRM/GMAP)

!     Modifications.
!     --------------
!        Original : APRIL 1991
!        Modification (removing second rotation) by K. YESSAD: JUNE 1991.
!        Modification (english comments, cleaning) by K. YESSAD: APRIL 1993.
!        Modification (opening/closing files or not) by D. Giard : July 1994
!        Modification (Reordering of spectral arrays) by L. Isaksen : 95-06-06
!        Modification (setup of local arrays) by D. Giard : 95-09-05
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
INTEGER_M :: KSPORTS
INTEGER_M :: KTYP
INTEGER_M :: KULDICO
INTEGER_M :: KULOUT
INTEGER_M :: KULROTC
INTEGER_M :: KUMCP
INTEGER_M :: KUMTP

!     DUMMY REAL SCALARS
REAL_B :: PRLOCEN
REAL_B :: PRLOREC

LOGICAL LDOPROT,LDOPDIL,LDMESSP
INTEGER_M :: KASM0(0:KNSMAX),KACM0(0:KNCMAX),KMYMS(1:KUMCP)
!     INPUT/OUTPUT:
REAL_B :: PSPECS(KFIELD*KSPEC2),PSPECC(KFIELD*KCPEC2)
!     LOCAL:
REAL_B :: ZSPECS(KFLDSUR,KSPEC2),ZSPECC(KFLDSUR,KCPEC2)
REAL_B :: ZSPEKC(KFLDSUR,KCPEC2)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ITYP2, JFIELD, JSE



!        0.    DUMMY ARGUMENTS CHECKING.
!        -------------------------------

!     * KFLDSUR:
IF (KFLDSUR < KFIELD) THEN
  WRITE (KULOUT,'(A)')&
   &' FATAL  : KFLDSUR MUST BE GREATER OR EQUAL THAN KFIELD.'
  CALL ABOR1('TRAGEO: ABOR1 CALLED')
ELSEIF (MOD(KFLDSUR,2) == 0) THEN
  WRITE (KULOUT,'(A)')&
   &' WARNING: KFLDSUR=ODD NUMBER WOULD BE BETTER FOR OPTIMIZATION.'
ENDIF
!     * KNSMAX,KNCMAX:
IF (KNCMAX < KNSMAX) THEN
  WRITE (KULOUT,'(A)')&
   &' FATAL  : KNCMAX MUST BE GREATER OR EQUAL THAN KNSMAX.'
  CALL ABOR1('TRAGEO: ABOR1 CALLED')
ENDIF
!     * KDIR:
IF (IABS(KDIR) /= 1) THEN
  WRITE (KULOUT,'(A)')' FATAL  : KDIR MUST BE EQUAL TO 1 OR -1.'
  CALL ABOR1('TRAGEO: ABOR1 CALLED')
ENDIF
!     * KTYP:
IF (KTYP /= 1.AND.KTYP /= 2) THEN
  WRITE (KULOUT,'(A)')' FATAL  : KTYP MUST BE EQUAL TO 1 OR 2.'
  CALL ABOR1('TRAGEO: ABOR1 CALLED')
ENDIF
!     * KSPORTS:
IF (KSPORTS /= 0.AND.KSPORTS /= 1) THEN
  WRITE (KULOUT,'(A)')' FATAL  : KSPORTS MUST BE EQUAL TO 0 OR 1.'
  CALL ABOR1('TRAGEO: ABOR1 CALLED')
ENDIF

!        1.    INITIAL TRANSFER IN WORK ARRAYS
!              AND OVERDIMENSIONING MANAGEMENT.
!        --------------------------------------


DO JFIELD=1,KFIELD
  DO JSE=1,KSPEC2
    ZSPECS(JFIELD,JSE)= _ZERO_
  ENDDO
ENDDO
DO JFIELD=1,KFIELD
  DO JSE=1,KCPEC2
    ZSPECC(JFIELD,JSE)= _ZERO_
    ZSPEKC(JFIELD,JSE)= _ZERO_
  ENDDO
ENDDO

IF (KDIR == 1) THEN
  IF (KTYP == 1) THEN
    DO JFIELD=1,KFIELD
      DO JSE=1,KSPEC2
        ZSPECS(JFIELD,JSE)=PSPECS((JSE-1)*KFIELD+JFIELD)
      ENDDO
    ENDDO
  ELSEIF (KTYP == 2) THEN
    DO JFIELD=1,KFIELD
      DO JSE=1,KSPEC2
        ZSPECS(JFIELD,JSE)=PSPECS((JFIELD-1)*KSPEC2+JSE)
      ENDDO
    ENDDO
  ENDIF
ELSEIF (KDIR == -1) THEN
  IF (KTYP == 1) THEN
    DO JFIELD=1,KFIELD
      DO JSE=1,KCPEC2
        ZSPECC(JFIELD,JSE)=PSPECC((JSE-1)*KFIELD+JFIELD)
      ENDDO
    ENDDO
  ELSEIF (KTYP == 2) THEN
    DO JFIELD=1,KFIELD
      DO JSE=1,KCPEC2
        ZSPECC(JFIELD,JSE)=PSPECC((JFIELD-1)*KCPEC2+JSE)
      ENDDO
    ENDDO
  ENDIF
ENDIF

!        2. and 3.   ROTATION AND DILATATION.
!        ------------------------------------

IF (KDIR == 1) THEN


!      Work sphere (lower troncature KNSMAX)
!      ------> Geographical sphere (upper troncature KNCMAX).

  IF (KSPORTS == 1) THEN

!      --- DILATATION+ROTATION. ---

    IF (KNSMAX == KNCMAX) THEN
      DO JFIELD=1,KFIELD
        DO JSE=1,KSPEC2
          ZSPECC(JFIELD,JSE)=ZSPECS(JFIELD,JSE)
        ENDDO
      ENDDO
    ELSE
      CALL SPODTS(KULDICO,LDOPDIL,KULOUT,LDMESSP,KFIELD,KFLDSUR,&
       &KNSMAX,KASM0,KSPEC2,KUMTP,KNCMAX,KACM0,KCPEC2,&
       &KMYMS,1,ZSPECS,ZSPECC)
    ENDIF

    IF(KNSMAX == KNCMAX) THEN
      ITYP2=0
    ELSE
      ITYP2=1
    ENDIF
    IF (LDMESSP)CALL TRMTON(KCPEC2,KNCMAX,KFLDSUR,ZSPECC)
    CALL SPORTS(KULROTC,LDOPROT,KULOUT,LDMESSP,KFIELD,KFLDSUR,&
     &KNSMAX,KNCMAX,KACM0,KCPEC2,KUMCP,KMYMS,&
     &ITYP2,'MATROTC',ZSPECC,ZSPEKC)

    IF (ABS(PRLOCEN-PRLOREC) >= 1.E-14_JPRB) THEN
      CALL SPOLTS(KULOUT,KFIELD,KFLDSUR,KNCMAX,KACM0,KCPEC2,&
       &KUMCP,KMYMS,PRLOREC-PRLOCEN,ZSPEKC,ZSPECC)
    ELSE
      DO JFIELD=1,KFIELD
        DO JSE=1,KCPEC2
          ZSPECC(JFIELD,JSE)=ZSPEKC(JFIELD,JSE)
        ENDDO
      ENDDO
    ENDIF
    IF (LDMESSP)CALL TRNTOM(KCPEC2,KNCMAX,KFLDSUR,ZSPECC)

  ELSEIF (KSPORTS == 0) THEN

!       --- DILATATION ---

    IF (KNSMAX == KNCMAX) THEN
      DO JFIELD=1,KFIELD
        DO JSE=1,KSPEC2
          ZSPECC(JFIELD,JSE)=ZSPECS(JFIELD,JSE)
        ENDDO
      ENDDO
    ELSE
      CALL SPODTS(KULDICO,LDOPDIL,KULOUT,LDMESSP,KFIELD,KFLDSUR,&
       &KNSMAX,KASM0,KSPEC2,KUMTP,KNCMAX,KACM0,KCPEC2,&
       &KMYMS,1,ZSPECS,ZSPECC)
    ENDIF

  ENDIF

ELSEIF (KDIR == -1) THEN


!      Geographical sphere (upper troncature KNCMAX)
!      ------> Work sphere (lower troncature KNSMAX).

  IF (KSPORTS == 1) THEN

!      --- ROTATION+CONTRACTION. ---

    IF (LDMESSP)CALL TRMTON(KCPEC2,KNCMAX,KFLDSUR,ZSPECC)
    IF (ABS(PRLOCEN-PRLOREC) >= 1.E-14_JPRB) THEN
      CALL SPOLTS(KULOUT,KFIELD,KFLDSUR,KNCMAX,KACM0,KCPEC2,&
       &KUMCP,KMYMS,PRLOCEN-PRLOREC,ZSPECC,ZSPEKC)
    ELSE
      DO JFIELD=1,KFIELD
        DO JSE=1,KCPEC2
          ZSPEKC(JFIELD,JSE)=ZSPECC(JFIELD,JSE)
        ENDDO
      ENDDO
    ENDIF

    IF(KNSMAX == KNCMAX) THEN
      ITYP2=0
    ELSE
      ITYP2=-1
    ENDIF
    CALL SPORTS(KULROTC,LDOPROT,KULOUT,LDMESSP,KFIELD,KFLDSUR,&
     &KNSMAX,KNCMAX,KACM0,KCPEC2,KUMCP,KMYMS,&
     &ITYP2,'MATROTC',ZSPEKC,ZSPECC)

    IF (LDMESSP)CALL TRNTOM(KCPEC2,KNCMAX,KFLDSUR,ZSPECC)
    IF (KNSMAX == KNCMAX) THEN
      DO JFIELD=1,KFIELD
        DO JSE=1,KSPEC2
          ZSPECS(JFIELD,JSE)=ZSPECC(JFIELD,JSE)
        ENDDO
      ENDDO
    ELSE
      CALL SPODTS(KULDICO,LDOPDIL,KULOUT,LDMESSP,KFIELD,KFLDSUR,&
       &KNSMAX,KASM0,KSPEC2,KUMTP,KNCMAX,KACM0,KCPEC2,&
       &KMYMS,-1,ZSPECS,ZSPECC)
    ENDIF

  ELSEIF (KSPORTS == 0) THEN

!       --- CONTRACTION ---

    IF (KNSMAX == KNCMAX) THEN
      DO JFIELD=1,KFIELD
        DO JSE=1,KSPEC2
          ZSPECS(JFIELD,JSE)=ZSPECC(JFIELD,JSE)
        ENDDO
      ENDDO
    ELSE
      CALL SPODTS(KULDICO,LDOPDIL,KULOUT,LDMESSP,KFIELD,KFLDSUR,&
       &KNSMAX,KASM0,KSPEC2,KUMTP,KNCMAX,KACM0,KCPEC2,&
       &KMYMS,-1,ZSPECS,ZSPECC)
    ENDIF

  ENDIF

ENDIF

!        4.    FINAL MEMORY TRANSFER
!              AND OVERDIMENSIONING MANAGEMENT.
!        --------------------------------------


IF (KDIR == -1) THEN
  IF (KTYP == 1) THEN
    DO JFIELD=1,KFIELD
      DO JSE=1,KSPEC2
        PSPECS((JSE-1)*KFIELD+JFIELD)=ZSPECS(JFIELD,JSE)
      ENDDO
    ENDDO
  ELSEIF (KTYP == 2) THEN
    DO JFIELD=1,KFIELD
      DO JSE=1,KSPEC2
        PSPECS((JFIELD-1)*KSPEC2+JSE)=ZSPECS(JFIELD,JSE)
      ENDDO
    ENDDO
  ENDIF
ELSEIF (KDIR == 1) THEN
  IF (KTYP == 1) THEN
    DO JFIELD=1,KFIELD
      DO JSE=1,KCPEC2
        PSPECC((JSE-1)*KFIELD+JFIELD)=ZSPECC(JFIELD,JSE)
      ENDDO
    ENDDO
  ELSEIF (KTYP == 2) THEN
    DO JFIELD=1,KFIELD
      DO JSE=1,KCPEC2
        PSPECC((JFIELD-1)*KCPEC2+JSE)=ZSPECC(JFIELD,JSE)
      ENDDO
    ENDDO
  ENDIF
ENDIF

RETURN
END SUBROUTINE TRAGEO



