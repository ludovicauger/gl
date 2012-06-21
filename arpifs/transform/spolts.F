      SUBROUTINE SPOLTS(KULOUT,KFIELD,KFLDSUR,
     &                  KNSMAX,KASM0,KSPEC2,KUMCP,KMYMS,
     &                  PRLON,PSPECI,PSPECF)
#ifdef DOC

!**** *SPOLTS* - Organisation of the longitude rotation of spectral
!                arrays for each wave number JN.

!     Purpose.
!     --------

!**   Interface.
!     ----------
!         *CALL* SPOLTS(KULOUT,KFIELD,KFLDSUR,
!                       KNSMAX,KASM0,KSPEC2,KUMCP,KMYMS,
!                       PRLON,PSPECI,PSPECF)

!        Explicit arguments :
!        --------------------

!      KULOUT      - Output logical unit.                             (INPUT)
!      KFIELD      - Number of fields to be transformed.              (INPUT)
!      KFLDSUR     - Odd number above KFIELD for dimensioning.        (INPUT)
!      KNSMAX      - Troncature.                                      (INPUT)
!      KASM0       - KASM0(JM): Index of the coefficient              (INPUT)
!                    corresponding to the wave number (m=JM,n=JM).
!      KSPEC2      - Dimension for spectral arrays (PSPECI,PSPECF).   (INPUT)
!      KUMCP       - Number of spectral waves handled by this         (INPUT)
!                    processor for KNSMAX
!      KMYMS       - actual wave numbers handled by this processor    (INPUT)
!      PRLON       - Longitude.                                       (INPUT)
!      PSPECI      - Fields before rotation.                          (INPUT)

!      PSPECF      - Fields after rotation.                           (OUTPUT)


!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals:
!     ----------
!        Calls SPROTL.
!        Called by TRAGEO and SPIROU.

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
      INTEGER KASM0(0:KNSMAX),KMYMS(1:KUMCP)
      REAL PSPECI(KFLDSUR,KSPEC2)
!     OUTPUT:
      REAL PSPECF(KFLDSUR,KSPEC2)
!     LOCAL:
      REAL ZC(KNSMAX),ZS(KNSMAX)


!        1.    DUMMY ARGUMENTS CHECKING.
!        -------------------------------

!     * KFLDSUR:
      IF (KFLDSUR.LT.KFIELD) THEN
        WRITE (KULOUT,'(A)')
     &  ' FATAL  : KFLDSUR MUST BE GREATER OR EQUAL THAN KFIELD.'
        CALL ABOR1('SPOLTS: ABOR1 CALLED')
      ELSEIF (MOD(KFLDSUR,2).EQ.0) THEN
        WRITE (KULOUT,'(A)')
     &  ' WARNING: KFLDSUR=ODD NUMBER WOULD BE BETTER FOR OPTIMIZATION.'
      ENDIF


!        2.    SINES AND COSINES COMPUTATION.
!        ------------------------------------

      DO JM=1,KNSMAX
        ZC(JM)=COS(PRLON*REAL(JM))
        ZS(JM)=SIN(PRLON*REAL(JM))
      ENDDO


!        3.    LONGITUDE ROTATION.
!        -------------------------

      DO JMLOC=1,KUMCP
        JN=KMYMS(JMLOC)

        CALL SPROTL(KULOUT,KFIELD,KFLDSUR,
     &   KNSMAX,KASM0,JN,KSPEC2,ZC,ZS,PSPECI,PSPECF)

      ENDDO

      RETURN
      END SUBROUTINE SPOLTS


