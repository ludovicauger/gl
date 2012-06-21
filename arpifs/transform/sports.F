      SUBROUTINE SPORTS(KULROT,LDOPEN,KULOUT,LDMESSP,KFIELD,KFLDSUR,
     &                  KNSMIN,KNSMAX,KASM0,KSPEC2,KUMCP,KMYMS,
     &                  KTYP2,CDNOM,PSPECI,PSPECF)
#ifdef DOC

!**** *SPORTS* - Organisation of rotations in spectral space, for
!                each total wave number JN. Reading of rotation
!                matrices is made on a LFI file.

!     Purpose.
!     --------

!**   Interface.
!     ----------
!         *CALL* SPORTS(KULROT,LDOPEN,KULOUT,LDMESSP,KFIELD,KFLDSUR,
!                       KNSMIN,KNSMAX,KASM0,KSPEC2,KUMCP,KMYMS,
!                       KTYP2,CDNOM,PSPECI,PSPECF)

!        Explicit arguments :
!        --------------------

!      KULROT      - Logical unit number where rotations matrices     (INPUT)
!                    are stored.
!      LDOPEN      - if .F., matrix files are to be opened and closed (INPUT)
!      KULOUT      - Output logical unit.                             (INPUT)
!      LDMESSP     - T. = distributed memory message passing version  (INPUT)
!                    used
!      KFIELD      - Number of spectral fields to be transformed.     (INPUT)
!      KFLDSUR     - Odd number above KFIELD for dimensioning.        (INPUT)
!      KNSMIN      - Integer between 0 and KNSMAX.                    (INPUT)
!      KNSMAX      - Troncature.                                      (INPUT)
!      KASM0       - KASM0(JM): index of the coefficient              (INPUT)
!                    corresponding to the wave number (m=JM,n=JM)
!      KSPEC2      - Dimension for spectral arrays (PSPECI,PSPECF).   (INPUT)
!      KUMCP       - Number of spectral waves handled by this         (INPUT)
!                    processor for KNSMAX
!      KMYMS       - actual wave numbers handled by this processor    (INPUT)
!      KTYP2       - KTYP2=0: All coefficients computed.              (INPUT)
!                             KNSMIN must be equal to KNSMAX.
!                  - KTYP2=1: For JN>KNSMIN and JM>KNSMIN
!                             PSPECI contains ZEROS.
!                  - KTYP2=-1: For JN>KNSMIN and JM>KNSMIN
!                              PSPECF contains ZEROS.
!      CDNOM       - Name for logical unit KULROT.                    (INPUT)
!      PSPECI      - Fields before rotation.                          (INPUT)

!      PSPECF      - Fields after rotation.                           (OUTPUT)


!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals:
!     ----------
!       Calls LFIOUV, LFIPOS, SPROTA, LFIFER.
!       Called by TRAGEO and SPIROU.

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
!        Modification by D. Giard : July 1994
!         (matrix files opened/closed earlier/later or not : LDOPEN)
!        Modified by L. Isaksen 95-06-06 : Reordering of spectral arrays
!     ------------------------------------------------------------------
#endif

!     INPUT:
      LOGICAL LDOPEN,LDMESSP
      INTEGER KASM0(0:KNSMAX),KMYMS(1:KUMCP)
      CHARACTER*7 CDNOM
      REAL PSPECI(KFLDSUR,KSPEC2)
!     OUTPUT:
      REAL PSPECF(KFLDSUR,KSPEC2)
!     LOCAL:
      CHARACTER*11 CLFIL


      IRP=0
      INARI=0

!        1.    DUMMY ARGUMENTS CHECKING.
!        -------------------------------

!     * KNSMIN,KNSMAX,KTYP2:
      IF (KNSMAX.LT.KNSMIN) THEN
        KNSMIN=KNSMAX
        WRITE (KULOUT,'(A)')
     &  ' WARNING: KNSMIN CHANGED; KNSMIN=KNSMAX.'
      ENDIF
      IF (IABS(KTYP2).GT.1) THEN
        WRITE (KULOUT,'(A)')
     &  ' FATAL  : KTYP2 MUST BE EQUAL TO -1,0 OR 1.'
        CALL ABOR1('SPORTS: ABOR1 CALLED')
      ENDIF
      IF (KTYP2.EQ.0.AND.KNSMAX.NE.KNSMIN) THEN
        WRITE (KULOUT,'(A)')
     &  ' FATAL  : IF KTYP2=0, KNSMAX MUST BE EQUAL TO KNSMIN.'
        CALL ABOR1('SPORTS: ABOR1 CALLED')
      ENDIF
      IF (KTYP2.NE.0.AND.KNSMAX.EQ.KNSMIN) THEN
        WRITE (KULOUT,'(A)')
     &  ' FATAL  : IF KNSMAX=KNSMIN, KTYP2 MUST BE EQUAL TO 0.'
        CALL ABOR1('SPORTS: ABOR1 CALLED')
      ENDIF
!     * KFLDSUR:
      IF (KFLDSUR.LT.KFIELD) THEN
        WRITE (KULOUT,'(A)')
     &  ' FATAL  : KFLDSUR MUST BE GREATER OR EQUAL THAN KFIELD.'
        CALL ABOR1('SPORTS: ABOR1 CALLED')
      ELSEIF (MOD(KFLDSUR,2).EQ.0) THEN
        WRITE (KULOUT,'(A)')
     &  ' WARNING: KFLDSUR=ODD NUMBER WOULD BE BETTER FOR OPTIMIZATION.'
      ENDIF


!        2.    ROTATIONS.
!        ----------------

      ISMXSUR=KNSMAX+1+MOD(KNSMAX,2)
      INAR=2*KNSMAX

      IF (.NOT.LDMESSP) THEN
        IF (LDOPEN) THEN
          CALL LFIPOS(IRP,KULROT)
        ELSE
          CALL LFIOUV(IRP,KULROT,.TRUE.,CDNOM,'UNKNOWN',.TRUE.,.FALSE.,
     &                1,INAR,INARI)
        ENDIF
      ENDIF

      DO JMLOC=1,KUMCP
        JN=KMYMS(JMLOC)
        IF (LDMESSP) THEN
          IF (LDOPEN) THEN
            CALL LFIPOS(IRP,KULROT)
          ELSE
            WRITE(CLFIL,'(A,I4.4)') CDNOM,JN
            CALL LFIOUV(IRP,KULROT,.TRUE.,CLFIL,'
     &       UNKNOWN',.TRUE.,.FALSE.,
     &       1,INAR,INARI)
          ENDIF
        ENDIF

        CALL SPROTA(KULROT,KULOUT,LDMESSP,KFIELD,KFLDSUR,KNSMIN,KNSMAX,
     &   ISMXSUR,KASM0,JN,KSPEC2,KTYP2,PSPECI,PSPECF)

        IF (LDMESSP) THEN
          IF (.NOT.LDOPEN) CALL LFIFER(IRP,KULROT,'UNKNOWN')
        ENDIF

      ENDDO

      IF (.NOT.LDMESSP) THEN
        IF (.NOT.LDOPEN) CALL LFIFER(IRP,KULROT,'UNKNOWN')
      ENDIF

      RETURN
      END SUBROUTINE SPORTS


