      SUBROUTINE VTRANAD(KSE,KSPEC2,PVORDI,PDIVDI,PTDI,PSPDI,PVOR,PDIV,
     &                   PT,KVMOD,KSIGN,KMODE)


      USE YOMDIM   , ONLY : NFLEVG
      USE YOMDYN   , ONLY : SIMO     ,SIMI     ,SIVP

#ifdef DOC
!**** *VTRANAD* - VERTICAL TRANSFORMS FOR NMI.ADJOINT

!     PURPOSE.   TO PERFORM THE VERTICAL TRANSFORMS REQUIRED DURING
!     --------   NORMAL MODE INITIALIZATION FOR A 3-D P. E. MODEL.ADJOINT

!**   INTERFACE.
!     ----------
!        *CALL* *VTRANAD(KSE,KSPEC2,PVORDI,PDIVDI,PTDI,PSPDI,PVOR,PDIV,PT,KSIGN,KMODE)

!        EXPLICIT ARGUMENTS :  KSE    - NUMBER OF COLUMNS PROCESSED
!        ------------------    KSPEC2 - "HORIZONTAL" DIMENSION OF ARRAYS
!                              PVORDI - VORTICITY   ) SPECTRAL COEFFS IN
!                              PDIVDI - DIVERGENCE  ) THE HORIZONTAL,
!                KMODE=1 |.....PTDI   - "P"         ) "PHYSICAL" SPACE IN
!                        |.....PSPDI  - NOT USED    ) THE VERTICAL

!                KMODE=2 |.....PTDI   - TEMPERATURE ) "PHYSICAL" SPACE IN
!                        |.....PSPDI  - LN(PS)      ) THE VERTICAL

!                              PVOR   - VORTICITY   ) SPECTRAL COEFFS IN THE
!                              PDIV   - DIVERGENCE  ) HORIZONTAL, "NORMAL MODE"
!                              PT     - "P"         ) SPACE IN THE VERTICAL

!                              KVMOD  - NUMBER OF VERTICAL MODES
!                              KSIGN  - = +1 FOR TRANSFORMS FROM NORMAL MODE
!                                            SPACE TO PHYSICAL SPACE,
!                                       = -1 FOR TRANSFORMS FROM PHYSICAL SPACE
!                                            TO NORMAL MODE SPACE.


!        IMPLICIT ARGUMENTS : none
!        ------------------

!     METHOD.   MULTIPLICATION OF COLUMN VECTORS BY THE MATRIX OF
!     -------   VERTICAL NORMAL MODES, OR ITS INVERSE.
!               EXTRA MANIPULATIONS BETWEEN T, LN(PS) AND "P",
!               DEPENDING ON KMODE.

!         see ARPEGE documentation vol1 chapter 5

!     EXTERNALS.  MXMAOP  - MATRIX MULTIPLY (CALLS SGEMMX)
!     ----------  SIGAMAD - operator gamma and mu
!                 SITNUAD - operator tau and nu

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        JEAN-NOEL THEPAUT    *METEO FRANCE EERM/CRMD*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 90-03-15
!        MODIFIED : 93-02-02 Bill Heckley - To allow flexibility of
!                                           T, ln(ps) as input or "P".
!        D. Giard : 93-04-05 KSPEC2 as argument
!        L. Isaksen: 95-01-11 Number of columns processed an argument
!        L. Isaksen: 95-06-06 Reordering of spectral arrays
!        L. Isaksen: 96-02-20 Adapted for Message Passing
!     ------------------------------------------------------------------

#endif
      IMPLICIT LOGICAL(L)

!     ------------------------------------------------------------------

      REAL PVORDI(NFLEVG,KSPEC2), PDIVDI(NFLEVG,KSPEC2)
      REAL PTDI(NFLEVG,KSPEC2), PSPDI(KSPEC2)
      REAL PVOR(KSPEC2,NFLEVG), PDIV(KSPEC2,NFLEVG), PT(KSPEC2,NFLEVG)

      REAL ZP(NFLEVG,KSE), ZT(KSE,NFLEVG)

!     ------------------------------------------------------------------

!*       0.    INITIALIZE LOCAL ARRAYS TO ZERO.
!              --------------------------------

      ZP(:,:)=0.
      ZT(:,:)=0.
!     ------------------------------------------------------------------

!*       1.    TRANSFORM TO NORMAL MODE SPACE
!              ------------------------------


      IF (KSIGN.EQ.-1) THEN

!*       1.2   COMPUTE AND TRANSFORM 'P'

        IF (KMODE.EQ.1) THEN
          CALL MXMAOP(SIMI,NFLEVG,1,PT,KSPEC2,1,PTDI,1,NFLEVG,NFLEVG,
     &                KVMOD,KSE)
        ELSE
          CALL MXMAOP(SIMI,NFLEVG,1,PT,KSPEC2,1,ZP,1,NFLEVG,NFLEVG,
     &                KVMOD,KSE)
          CALL SIGAMAD(1,NFLEVG,ZP,PTDI,PSPDI,KSE)
        ENDIF

!*       1.1   VORTICITY AND DIVERGENCE

        CALL MXMAOP(SIMI,NFLEVG,1,PDIV,KSPEC2,1,PDIVDI,1,NFLEVG,
     &         NFLEVG,KVMOD,KSE)
        CALL MXMAOP(SIMI,NFLEVG,1,PVOR,KSPEC2,1,PVORDI,1,NFLEVG,
     &         NFLEVG,KVMOD,KSE)


!     ------------------------------------------------------------------


!*       2.   TRANSFORM TO PHYSICAL SPACE
!             ---------------------------

      ELSEIF (KSIGN.EQ.+1) THEN

!*       2.2   COMPUTE T, PS

        IF (KMODE.EQ.1) THEN
          CALL MXMAOP(SIMO,NFLEVG,1,PTDI,1,NFLEVG,PT,KSPEC2,1,
     &     KVMOD,NFLEVG,KSE)
        ELSE

!*        COMPUTE PS and T

          CALL SITNUAD(1,NFLEVG,ZP,PTDI,PSPDI,KSE)

!*        COMPUTE (B)-1 P

          CALL MXMAOP(SIMO,NFLEVG,1,ZP,1,NFLEVG,ZT,KSE,1,
     &                KVMOD,NFLEVG,KSE)

          DO JM=1,KVMOD
            DO JL=1,KSE
              PT(JL,JM)=PT(JL,JM)+ZT(JL,JM)/SIVP(JM)
              ZT(JL,JM)=0.
            ENDDO
          ENDDO
        ENDIF

!*       2.1   VORTICITY AND DIVERGENCE

        CALL MXMAOP(SIMO,NFLEVG,1,PDIVDI,1,NFLEVG,PDIV,KSPEC2,1,
     &         KVMOD,NFLEVG,KSE)
        CALL MXMAOP(SIMO,NFLEVG,1,PVORDI,1,NFLEVG,PVOR,KSPEC2,1,
     &         KVMOD,NFLEVG,KSE)


      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE VTRANAD

