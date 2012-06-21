      SUBROUTINE SPODTS(KULDICO,LDOPEN,KULOUT,LDMESSP,KFIELD,KFLDSUR,
     &                  KNSMAX,KASM0,KSPEC2,KUMTP,KNCMAX,KACM0,KCPEC2,
     &                  KMYMS,KDIR,PSPECS,PSPECC)
#ifdef DOC

!**** *SPODTS* - Organisation of dilatations in spectral space, for
!                each zonal wave number JM. Reading of dilatation
!                matrices is made on a LFI file.

!     Purpose.
!     --------

!**   Interface.
!     ----------
!         *CALL* SPODTS(KULDICO,LDOPEN,KULOUT,LDMESSP,KFIELD,KFLDSUR,
!                       KNSMAX,KASM0,KSPEC2,KUMTP,KNCMAX,KACM0,KCPEC2,
!                       KMYMS,KDIR,PSPECS,PSPECC)

!        Explicit arguments :
!        --------------------

!      KULDICO     - Logical unit number where dilatation matrices    (INPUT)
!                    are stored.
!      LDOPEN      - if .F., matrix files are to be opened and closed (INPUT)
!      KULOUT      - Output logical unit.                             (INPUT)
!      LDMESSP     - T. = distributed memory message passing version  (INPUT)
!                    used 
!      KFIELD      - Number of spectral fields to be transformed.     (INPUT)
!      KFLDSUR     - Odd number above KFIELD for dimensioning.        (INPUT)
!      KNSMAX      - Smaller troncature.                              (INPUT)
!      KASM0       - KASM0(JM): index of the coefficient              (INPUT)
!                    corresponding to the wave number (m=JM,n=JM)
!                    for the smaller troncature.
!      KSPEC2      - Dimension for the spectral array PSPECS.         (INPUT)
!      KUMTP       - Number of spectral waves handled by this         (INPUT)
!                    processor for KNSMAX
!      KNCMAX      - Larger troncature.                               (INPUT)
!      KACM0       - KACM0(JM): index of the coefficient              (INPUT)
!                    corresponding to the wave number (m=JM,n=JM)
!                    for the larger troncature.
!      KCPEC2      - Dimension for the spectral array PSPECC.         (INPUT)
!      KMYMS       - actual wave numbers handled by this processor    (INPUT)
!      KDIR        - KDIR=1:  Dilatation (RSTRET).                    (INPUT)
!                    KDIR=-1: Contraction.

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

!     Externals:
!     ----------
!       Calls LFIOUV, LFIPOS, SPDICO, LFIFER.
!       Called by TRAGEO.

!     Reference.
!     ----------
!        ARPEGE/IFS note number 19 (in French).

!     Author.
!     -------
!        K. YESSAD. (METEO-FRANCE/CNRM/GMAP)

!     Modifications.
!     --------------
!        Original : JANUARY 1991
!        Modification (english comments, cleaning) by K. YESSAD: APRIL 1993.
!        Modification by D. Giard : July 1994
!         (matrix files opened/closed earlier/later or not : LDOPEN)
!        Modified by L. Isaksen  95-06-06 : Reordering of spectral arrays
!     ------------------------------------------------------------------
#endif


!     INPUT:
      LOGICAL LDOPEN, LDMESSP
      INTEGER KASM0(0:KNSMAX),KACM0(0:KNCMAX),KMYMS(1:KUMTP)
!     INPUT/OUTPUT:
      REAL PSPECS(KFLDSUR,KSPEC2),PSPECC(KFLDSUR,KCPEC2)
!     LOCAL:
      CHARACTER*13 CLNOM

      IRP=0
      INARI=0

!        1.    DUMMY ARGUMENTS CHECKING.
!        -------------------------------

!     * KFLDSUR:
      IF (KFLDSUR.LT.KFIELD) THEN
        WRITE (KULOUT,'(A)')
     &  ' FATAL  : KFLDSUR MUST BE GREATER OR EQUAL THAN KFIELD.'
        CALL ABOR1('SPODTS: ABOR1 CALLED')
      ELSEIF (MOD(KFLDSUR,2).EQ.0) THEN
        WRITE (KULOUT,'(A)')
     &  ' WARNING: KFLDSUR=ODD NUMBER WOULD BE BETTER FOR OPTIMIZATION.'
      ENDIF
!     * KNSMAX,KNCMAX:
      IF (KNCMAX.LT.KNSMAX) THEN
        WRITE (KULOUT,'(A)')
     &  ' FATAL  : KNCMAX MUST BE GREATER OR EQUAL THAN KNSMAX.'
        CALL ABOR1('SPODTS: ABOR1 CALLED')
      ENDIF
!     * KDIR:
      IF (IABS(KDIR).NE.1) THEN
        WRITE (KULOUT,'(A)')
     &  ' FATAL  : KDIR MUST BE EQUAL TO 1 OR -1.'
        CALL ABOR1('SPODTS: ABOR1 CALLED')
      ENDIF


!        2.    DILATATIONS OR CONTRACTIONS.
!        ----------------------------------

      ISMXSUR=KNSMAX+1+MOD(KNSMAX,2)
      ICMXSUR=KNCMAX+1+MOD(KNCMAX,2)
      INAR=KNSMAX+1

      IF (.NOT.LDMESSP) THEN
        IF (LDOPEN) THEN
          CALL LFIPOS(IRP,KULDICO)
        ELSEIF (KDIR.EQ.1) THEN
          CALL LFIOUV(IRP,KULDICO,.TRUE.,'MATDILA','UNKNOWN',.TRUE.,
     &                .FALSE.,1,INAR,INARI)
        ELSEIF (KDIR.EQ.-1) THEN
          CALL LFIOUV(IRP,KULDICO,.TRUE.,'MATCONT','UNKNOWN',.TRUE.,
     &                .FALSE.,1,INAR,INARI)
        ENDIF
      ENDIF

      DO JMLOC=1,KUMTP
        JM=KMYMS(JMLOC)
        IF (LDMESSP) THEN
          IF (LDOPEN) THEN
            CALL LFIPOS(IRP,KULDICO)
          ELSEIF (KDIR.EQ.1) THEN
            WRITE(CLNOM,'(A,I4.4)') 'MATDILA',JM
            CALL LFIOUV(IRP,KULDICO,.TRUE.,CLNOM,'UNKNOWN',.TRUE.,
     &       .FALSE.,1,INAR,INARI)
          ELSEIF (KDIR.EQ.-1) THEN
            WRITE(CLNOM,'(A,I4.4)') 'MATDILA',JM
            CALL LFIOUV(IRP,KULDICO,.TRUE.,CLNOM,'UNKNOWN',.TRUE.,
     &       .FALSE.,1,INAR,INARI)
          ENDIF
        ENDIF

        CALL SPDICO(KULDICO,KULOUT,LDMESSP,KFIELD,KFLDSUR,
     &   KNSMAX,ISMXSUR,KASM0,KSPEC2,
     &   KNCMAX,ICMXSUR,KACM0,KCPEC2,
     &   JM,KDIR,PSPECS,PSPECC)

        IF (LDMESSP) THEN
          IF (.NOT.LDOPEN) CALL LFIFER(IRP,KULDICO,'UNKNOWN')
        ENDIF

      ENDDO

      IF (.NOT.LDMESSP) THEN
        IF (.NOT.LDOPEN) CALL LFIFER(IRP,KULDICO,'UNKNOWN')
      ENDIF

      RETURN
      END SUBROUTINE SPODTS


