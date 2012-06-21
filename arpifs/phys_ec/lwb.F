      SUBROUTINE LWB 
     & ( KIDIA, KFDIA, KLON  , KLEV  , KMODE 
     & , PDT0 , PTAVE, PTL
     & , PB   , PBINT, PBSUR , PBTOP , PDBSL
     & , PGA  , PGB  , PGASUR, PGBSUR, PGATOP, PGBTOP    
     & )

!**** *LWB*   - COMPUTES BLACK-BODY FUNCTIONS FOR LONGWAVE CALCULATIONS

!     PURPOSE.
!     --------
!           COMPUTES PLANCK FUNCTIONS

!**   INTERFACE.
!     ----------

!        EXPLICIT ARGUMENTS :
!        --------------------
!     ==== INPUTS ===
! PDT0   : (KLON)            ; SURFACE TEMPERATURE DISCONTINUITY
! PTAVE  : (KLON,KLEV)       ; TEMPERATURE
! PTL    : (KLON,KLEV+1)     ; HALF LEVEL TEMPERATURE
!     ==== OUTPUTS ===
! PB     : (KLON,NINT,KLEV+1); SPECTRAL HALF LEVEL PLANCK FUNCTION
! PBINT  : (KLON,KLEV+1)     ; HALF LEVEL PLANCK FUNCTION
! PBSUR  : (KLON,NINT)       ; SURFACE SPECTRAL PLANCK FUNCTION
! PBTOP  : (KLON,NINT)       ; TOP SPECTRAL PLANCK FUNCTION
! PDBSL  : (KLON,NINT,KLEV*2); SUB-LAYER PLANCK FUNCTION GRADIENT
! PGA    : (KLON,8,2,KLEV)   ; dB/dT-weighted LAYER PADE APPROXIMANTS
! PGB    : (KLON,8,2,KLEV)   ; dB/dT-weighted LAYER PADE APPROXIMANTS
! PGASUR, PGBSUR (KLON,8,2)  ; SURFACE PADE APPROXIMANTS
! PGATOP, PGBTOP (KLON,8,2)  ; T.O.A. PADE APPROXIMANTS

!        IMPLICIT ARGUMENTS :   NONE
!        --------------------

!     METHOD.
!     -------

!          1. COMPUTES THE PLANCK FUNCTION ON ALL LEVELS AND HALF LEVELS
!     FROM A POLYNOMIAL DEVELOPMENT OF PLANCK FUNCTION

!     EXTERNALS.
!     ----------

!          NONE

!     REFERENCE.
!     ----------

!        SEE RADIATION'S PART OF THE MODEL'S DOCUMENTATION AND
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS           "

!     AUTHOR.
!     -------
!        JEAN-JACQUES MORCRETTE  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 89-07-14

!-----------------------------------------------------------------------

      USE YOELW    , ONLY : MXIXT    ,NINT     ,NIPD     ,PDGA     ,
     &            PDGB     ,TINTP    ,TSTAND   ,TSTP     ,XP

      IMPLICIT LOGICAL (L)

!-----------------------------------------------------------------------

!*       0.1   ARGUMENTS
!              ---------

      REAL PDT0(KLON),PTAVE(KLON,KLEV),PTL(KLON,KLEV+1)

      REAL PB(KLON,NINT,KLEV+1)   , PBINT(KLON,KLEV+1)
     &  ,  PBSUR(KLON,NINT)       ,  PBTOP(KLON,NINT)   
     &  ,  PDBSL(KLON,NINT,KLEV*2)
     &  ,  PGA(KLON,NIPD,2,KLEV)  , PGB(KLON,NIPD,2,KLEV)
     &  ,  PGASUR(KLON,NIPD,2)    , PGBSUR(KLON,NIPD,2)
     &  ,  PGATOP(KLON,NIPD,2)    , PGBTOP(KLON,NIPD,2)

!-------------------------------------------------------------------------

!*       0.2   LOCAL ARRAYS
!              ------------
      INTEGER INDB(KLON)   , INDS(KLON)
      REAL ZBLAY(KLON,KLEV), ZBLEV(KLON,KLEV+1)
     &  ,  ZRES(KLON)      , ZRES2(KLON)
     &  ,  ZTI(KLON)       , ZTI2(KLON)

!     ------------------------------------------------------------------


!*         1.0     PLANCK FUNCTIONS AND GRADIENTS
!                  ------------------------------

      ILEV2=2*KLEV
      INUS=1
      INUE=NINT
      IF (KMODE.EQ.2) THEN
        INUS=3
        INUE=4
      ENDIF   

      DO JK = 1 , KLEV+1
        DO JL = KIDIA,KFDIA
          PBINT(JL,JK) = 0.
        ENDDO
      ENDDO
 
      DO JNU=1,NINT
        DO JL=KIDIA,KFDIA
          PBSUR(JL,JNU)=0.
          PBTOP(JL,JNU)=0.
        ENDDO
        DO JK=1,KLEV
          DO JL=KIDIA,KFDIA
            PB(JL,JNU,JK)=0.
          ENDDO
        ENDDO
        DO JK=1,ILEV2
          DO JL=KIDIA,KFDIA
            PDBSL(JL,JNU,JK)=0.
          ENDDO
        ENDDO
      ENDDO

      DO JNU=INUS,INUE


!*         1.1   LEVELS FROM SURFACE TO KLEV
!                ----------------------------

        DO JK = 1 , KLEV
          DO JL = KIDIA,KFDIA
            ZTI(JL)=(PTL(JL,JK)-TSTAND)/TSTAND
            ZRES(JL) = XP(1,JNU)+ZTI(JL)*(XP(2,JNU)+ZTI(JL)*(XP(3,JNU)
     &       +ZTI(JL)*(XP(4,JNU)+ZTI(JL)*(XP(5,JNU)+ZTI(JL)*(XP(6,JNU)
     &       )))))
            PBINT(JL,JK)=PBINT(JL,JK)+ZRES(JL)
            PB(JL,JNU,JK)= ZRES(JL)
            ZBLEV(JL,JK) = ZRES(JL)

            ZTI2(JL)=(PTAVE(JL,JK)-TSTAND)/TSTAND
            ZRES2(JL)=XP(1,JNU)+ZTI2(JL)*(XP(2,JNU)+ZTI2(JL)*(XP(3,JNU)
     &       +ZTI2(JL)*(XP(4,JNU)+ZTI2(JL)*(XP(5,JNU)+ZTI2(JL)*(XP(6,
     &  JNU)
     &       )))))
            ZBLAY(JL,JK) = ZRES2(JL)
          ENDDO
        ENDDO


!*         1.2   TOP OF THE ATMOSPHERE AND SURFACE
!                ---------------------------------

        DO JL = KIDIA,KFDIA
          ZTI(JL)=(PTL(JL,KLEV+1)-TSTAND)/TSTAND
          ZTI2(JL) = (PTL(JL,1) + PDT0(JL) - TSTAND) / TSTAND
          ZRES(JL) = XP(1,JNU)+ZTI(JL)*(XP(2,JNU)+ZTI(JL)*(XP(3,JNU)
     &     +ZTI(JL)*(XP(4,JNU)+ZTI(JL)*(XP(5,JNU)+ZTI(JL)*(XP(6,JNU)
     &     )))))
          ZRES2(JL) = XP(1,JNU)+ZTI2(JL)*(XP(2,JNU)+ZTI2(JL)*(XP(3,JNU)
     &     +ZTI2(JL)*(XP(4,JNU)+ZTI2(JL)*(XP(5,JNU)+ZTI2(JL)*(XP(6,JNU)
     &     )))))
          PBINT(JL,KLEV+1) = PBINT(JL,KLEV+1)+ZRES(JL)
          PB(JL,JNU,KLEV+1)= ZRES(JL)
          ZBLEV(JL,KLEV+1) = ZRES(JL)
          PBTOP(JL,JNU) = ZRES(JL)
          PBSUR(JL,JNU) = ZRES2(JL)
        ENDDO


!*         1.3   GRADIENTS IN SUB-LAYERS
!                -----------------------

        DO JK = 1 , KLEV
          JK2 = 2 * JK
          JK1 = JK2 - 1
          DO JL = KIDIA,KFDIA
            PDBSL(JL,JNU,JK1) = ZBLAY(JL,JK  ) - ZBLEV(JL,JK)
            PDBSL(JL,JNU,JK2) = ZBLEV(JL,JK+1) - ZBLAY(JL,JK)
          ENDDO
        ENDDO

      ENDDO

!*         2.0   CHOOSE THE RELEVANT SETS OF PADE APPROXIMANTS
!                ---------------------------------------------

      DO JL=KIDIA,KFDIA
        ZDSTO1 = (PTL(JL,KLEV+1)-TINTP(1)) / TSTP
        IXTOX = MAX( 1, MIN( MXIXT, INT( ZDSTO1 + 1. ) ) )
        ZDSTOX = (PTL(JL,KLEV+1)-TINTP(IXTOX))/TSTP
        IF (ZDSTOX.LT.0.5) THEN
          INDTO=IXTOX
        ELSE
          INDTO=IXTOX+1
        ENDIF
        INDB(JL)=INDTO
        ZDST1 = (PTL(JL,1)-TINTP(1)) / TSTP
        IXTX = MAX( 1, MIN( MXIXT, INT( ZDST1 + 1. ) ) )
        ZDSTX = (PTL(JL,1)-TINTP(IXTX))/TSTP
        IF (ZDSTX.LT.0.5) THEN
          INDT=IXTX
        ELSE
          INDT=IXTX+1
        ENDIF
        INDS(JL)=INDT
      ENDDO

      DO JF=1,2
        DO JG=1,NIPD
          DO JL=KIDIA,KFDIA
            INDSU=INDS(JL)
            PGASUR(JL,JG,JF)=PDGA(INDSU,2*JG-1,JF)
            PGBSUR(JL,JG,JF)=PDGB(INDSU,2*JG-1,JF)
            INDTP=INDB(JL)
            PGATOP(JL,JG,JF)=PDGA(INDTP,2*JG-1,JF)
            PGBTOP(JL,JG,JF)=PDGB(INDTP,2*JG-1,JF)
          ENDDO
        ENDDO
      ENDDO


      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
          ZDST1 = (PTAVE(JL,JK)-TINTP(1)) / TSTP
          IXTX = MAX( 1, MIN( MXIXT, INT( ZDST1 + 1. ) ) )
          ZDSTX = (PTAVE(JL,JK)-TINTP(IXTX))/TSTP
          IF (ZDSTX.LT.0.5) THEN
            INDT=IXTX
          ELSE
            INDT=IXTX+1
          ENDIF
          INDB(JL)=INDT
        ENDDO

        DO JF=1,2
          DO JG=1,NIPD
            DO JL=KIDIA,KFDIA
              INDT=INDB(JL)
              PGA(JL,JG,JF,JK)=PDGA(INDT,2*JG,JF)
              PGB(JL,JG,JF,JK)=PDGB(INDT,2*JG,JF)
            ENDDO
          ENDDO
        ENDDO


      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE LWB
