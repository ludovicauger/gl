      SUBROUTINE SPDICO(KULDICO,KULOUT,LDMESSP,KFIELD,KFLDSUR,
     &                  KNSMAX,KSMXSUR,KASM0,KSPEC2,
     &                  KNCMAX,KCMXSUR,KACM0,KCPEC2,
     &                  KM,KDIR,PSPECS,PSPECC)
#ifdef DOC

!**** *SPDICO* - Dilatations in spectral space, for
!                the zonal wave number KM. Reading of dilatation
!                matrices is made on a LFI file.

!     Purpose.
!     --------

!**   Interface.
!     ----------
!         *CALL* SPDICO(KULDICO,KULOUT,LDMESSP,KFIELD,KFLDSUR,
!                       KNSMAX,KSMXSUR,KASM0,KSPEC2,
!                       KNCMAX,KCMXSUR,KACM0,KCPEC2,
!                       KM,KDIR,PSPECS,PSPECC)

!        Explicit arguments :
!        --------------------

!      KULDICO     - Logical unit number where dilatation matrices    (INPUT)
!                    are stored.
!      KULOUT      - Output logical unit.                             (INPUT)
!      LDMESSP     - T. = distributed memory message passing version  (INPUT)
!                    used
!      KFIELD      - Number of spectral fields to be transformed.     (INPUT)
!      KFLDSUR     - Odd number above KFIELD for dimensioning.        (INPUT)
!      KNSMAX      - Smaller troncature.                              (INPUT)
!      KSMXSUR     - Odd number above KNSMAX+1.                       (INPUT)
!      KASM0       - KASM0    : index of the coefficient              (INPUT)
!                    corresponding to the wave number (m=KM,n=KM)
!                    for the smaller troncature.
!      KSPEC2      - Dimension for the spectral array PSPECS.         (INPUT)
!      KNCMAX      - Larger troncature.                               (INPUT)
!      KCMXSUR     - Odd number above KNCMAX+1.                       (INPUT)
!      KACM0       - KACM0    : index of the coefficient              (INPUT)
!                    corresponding to the wave number (m=KM,n=KM)
!                    for the larger troncature.
!      KCPEC2      - Dimension for the spectral array PSPECC.         (INPUT)
!      KM          - Wave number.                                     (INPUT)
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
!       Calls LFILEC, MXMAOP.
!       Called by SPODTS.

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
!        Modified by L.Isaksen 95-06-06 : Reordering of spectral arrays
!        Modified by DG+JFE    95-08-31 : corrections
!     ------------------------------------------------------------------
#endif


!     INPUT:
      LOGICAL LDMESSP
      INTEGER KASM0(0:KNSMAX),KACM0(0:KNCMAX)
!     INPUT/OUTPUT:
      REAL PSPECS(KFLDSUR,KSPEC2),PSPECC(KFLDSUR,KCPEC2)
!     LOCAL:
      REAL ZDICO(KCMXSUR,KSMXSUR)
      REAL ZDICOLU((KNSMAX+1)*(KNCMAX+1))
      REAL ZSPECS(KSMXSUR,2*KFIELD),ZSPECC(KCMXSUR,2*KFIELD)
      CHARACTER*16 CLDICO
      CHARACTER*7 CLNOM


      IF (KDIR.EQ.1) THEN
        CLNOM='MATDILA'
      ELSEIF (KDIR.EQ.-1) THEN
        CLNOM='MATCONT'
      ENDIF

      IRP=0
      IF (LDMESSP) THEN
        WRITE (CLDICO,'(A,I5.4)') 'WNUM',KM
        CALL LFILEC(IRP,KULDICO,CLDICO,ZDICOLU(1),
     &                (KNSMAX+1-KM)*(KNCMAX+1-KM))
        CALL DISSTDC(KM,KNSMAX,KNCMAX,CLNOM,ZDICOLU)
      ENDIF

      IF (KM.EQ.0) THEN

!       CASE KM=0

        IF (.NOT.LDMESSP) THEN
          WRITE (CLDICO,'(A,I5.4)') 'WNUM 0000'
          CALL LFILEC(IRP,KULDICO,CLDICO,ZDICOLU(1),
     &                (KNSMAX+1)*(KNCMAX+1))
        ENDIF

        IND=-(KNCMAX+1)
        DO JS=1,KNSMAX+1
          IND=IND+KNCMAX+1
          DO JC=1,KNCMAX+1
            ZDICO(JC,JS)=ZDICOLU(IND+JC)
          ENDDO
        ENDDO

        IF (KDIR.EQ.1) THEN

          DO JFIELD=1,KFIELD
            DO JN=0,KNSMAX
              ZSPECS(JN+1,JFIELD)=PSPECS(JFIELD,KASM0(0)+JN*2)
            ENDDO
          ENDDO

          CALL MXMAOP(ZDICO,1,KCMXSUR,
     &                ZSPECS,1,KSMXSUR,
     &                ZSPECC,1,KCMXSUR,
     &                KNCMAX+1,KNSMAX+1,KFIELD)

          DO JFIELD=1,KFIELD
            DO JN=0,KNCMAX
              PSPECC(JFIELD,KACM0(0)+JN*2)=ZSPECC(JN+1,JFIELD)
            ENDDO
          ENDDO

        ELSEIF (KDIR.EQ.-1) THEN

          DO JFIELD=1,KFIELD
            DO JN=0,KNCMAX
              ZSPECC(JN+1,JFIELD)=PSPECC(JFIELD,KACM0(0)+JN*2)
            ENDDO
          ENDDO

          CALL MXMAOP(ZDICO,KCMXSUR,1,
     &                ZSPECC,1,KCMXSUR,
     &                ZSPECS,1,KSMXSUR,
     &                KNSMAX+1,KNCMAX+1,KFIELD)

          DO JFIELD=1,KFIELD
            DO JN=0,KNSMAX
              PSPECS(JFIELD,KASM0(0)+JN*2)=ZSPECS(JN+1,JFIELD)
            ENDDO
          ENDDO

        ENDIF

      ELSEIF (KM.GT.0) THEN

!       CASE KM=1 TO KNSMAX

        IF (.NOT.LDMESSP) THEN
          WRITE (CLDICO,'(A,I5.4)') 'WNUM',KM
          CALL LFILEC(IRP,KULDICO,CLDICO,ZDICOLU(1),
     &                (KNSMAX+1-KM)*(KNCMAX+1-KM))
        ENDIF

        IND=-(KNCMAX+1-KM)
        DO JS=1,KNSMAX+1-KM
          IND=IND+KNCMAX+1-KM
          DO JC=1,KNCMAX+1-KM
            ZDICO(JC,JS)=ZDICOLU(IND+JC)
          ENDDO
        ENDDO

        IF (KDIR.EQ.1) THEN

          DO JFIELD=1,KFIELD
            DO JN=KM,KNSMAX
              ISP=KASM0(KM)+(JN-KM)*2
              ZSPECS(JN+1-KM,2*JFIELD-1)=PSPECS(JFIELD,ISP+1)
              ZSPECS(JN+1-KM,2*JFIELD  )=PSPECS(JFIELD,ISP  )
            ENDDO
          ENDDO

          CALL MXMAOP(ZDICO,1,KCMXSUR,
     &                ZSPECS,1,KSMXSUR,
     &                ZSPECC,1,KCMXSUR,
     &                KNCMAX+1-KM,KNSMAX+1-KM,2*KFIELD)

          DO JFIELD=1,KFIELD
            DO JN=KM,KNCMAX
              ISP=KACM0(KM)+(JN-KM)*2
              PSPECC(JFIELD,ISP+1)=ZSPECC(JN+1-KM,2*JFIELD-1)
              PSPECC(JFIELD,ISP  )=ZSPECC(JN+1-KM,2*JFIELD  )
            ENDDO
          ENDDO

        ELSEIF (KDIR.EQ.-1) THEN

          DO JFIELD=1,KFIELD
            DO JN=KM,KNCMAX
              ISP=KACM0(KM)+(JN-KM)*2
              ZSPECC(JN+1-KM,2*JFIELD-1)=PSPECC(JFIELD,ISP+1)
              ZSPECC(JN+1-KM,2*JFIELD  )=PSPECC(JFIELD,ISP  )
            ENDDO
          ENDDO

          CALL MXMAOP(ZDICO,KCMXSUR,1,
     &                ZSPECC,1,KCMXSUR,
     &                ZSPECS,1,KSMXSUR,
     &                KNSMAX+1-KM,KNCMAX+1-KM,2*KFIELD)

          DO JFIELD=1,KFIELD
            DO JN=KM,KNSMAX
              ISP=KASM0(KM)+(JN-KM)*2
              PSPECS(JFIELD,ISP+1)=ZSPECS(JN+1-KM,2*JFIELD-1)
              PSPECS(JFIELD,ISP  )=ZSPECS(JN+1-KM,2*JFIELD  )
            ENDDO
          ENDDO

        ENDIF

      ENDIF

      RETURN
      END SUBROUTINE SPDICO


