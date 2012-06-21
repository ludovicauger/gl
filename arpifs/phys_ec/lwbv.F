      SUBROUTINE LWBV ( KIDIA,KFDIA,KLON,KLEV
     &  , KMODE,KFLUX,KRAD,KLIM
     &  , PDP,PDT0,PEMIS,PPMB,PTL
     &  , PTAVE
     &  , PCOLC,PFLUC
     &  , PABCU,PBINT,PBSUI,PCTS,PCNTRB,PFDN,PFUP)

!**** *LWBV*   - COMPUTE PLANCK FUNC., PERF. VERT. INTEGRATION

!     PURPOSE.
!     --------
!           TO COMPUTE THE PLANCK FUNCTION AND PERFORM THE
!           VERTICAL INTEGRATION. SPLIT OUT FROM LW FOR MEMORY
!           SAVING

!**   INTERFACE.
!     ----------

!        *LWVB* IS CALLED FROM *LW*

!        EXPLICIT ARGUMENTS :
!        --------------------
! PDP    : (KLON,KLEV)       ; LAYER PRESSURE THICKNESS
! PDT0   : (KLON)             ; SURFACE TEMPERATURE DISCONTINUITY
! PEMIS  : (KLON)             ; SURFACE EMISSIVITY
! PPMB   : (KLON,KLEV+1)     ; HALF LEVEL PRESSURE
! PTAVE  : (KLON,KLEV)       ; TEMPERATURE
! PTL    : (KLON,KLEV+1)     ; HALF LEVEL TEMPERATURE
!     ==== OUTPUTS ===

!        IMPLICIT ARGUMENTS :   NONE
!        --------------------

!     METHOD.
!     -------

!          1. COMPUTES THE PLANCK FUNCTIONS ON THE INTERFACES AND THE
!     GRADIENT OF PLANCK FUNCTIONS IN THE LAYERS.
!          2. PERFORMS THE VERTICAL INTEGRATION DISTINGUISHING THE CON-
!     TRIBUTIONS OF THE ADJACENT AND DISTANT LAYERS AND THOSE FROM THE
!     BOUNDARIES.
!          3. COMPUTES THE CLEAR-SKY COOLING RATES.

!     EXTERNALS.
!     ----------

!          *LWB*, *LWV*

!     REFERENCE.
!     ----------

!        SEE RADIATION'S PART OF THE MODEL'S DOCUMENTATION AND
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHOR.
!     -------
!        JEAN-JACQUES MORCRETTE  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 89-07-14
!        MODIFICATION : 93-10-15 M.HAMRUD (SPLIT OUT FROM LW TO SAVE
!                                          MEMORY)
!-----------------------------------------------------------------------

      USE YOMCST   , ONLY : R
      USE YOELW    , ONLY : NINT     ,NUA
      USE YOERDU   , ONLY : NUAER    ,NTRAER   ,RCDAY

      IMPLICIT LOGICAL (L)

!-----------------------------------------------------------------------

!*       0.1   ARGUMENTS
!              ---------

      REAL PDP(KLON,KLEV)
     &  ,  PDT0(KLON)        ,PEMIS(KLON)       ,PPMB(KLON,KLEV+1)
     &  ,  PTL(KLON,KLEV+1)
     &  ,  PTAVE(KLON,KLEV)

      REAL PCOLC(KLON,KLEV), PFLUC(KLON,2,KLEV+1)

      REAL PABCU(KLON,NUA,3*KLEV+1)
     &  ,  PBINT(KLON,KLEV+1)
     &  ,  PBSUI(KLON)
     &  ,  PCTS(KLON,KLEV), PCNTRB(KLON,KLEV+1,KLEV+1)
     &  ,  PFDN(KLON,KLEV+1)
     &  ,  PFUP(KLON,KLEV+1)

!-------------------------------------------------------------------------

!*       0.2   LOCAL ARRAYS
!              ------------
      REAL ZB(KLON,NINT,KLEV+1)
     &  ,  ZBSUR(KLON,NINT), ZBTOP(KLON,NINT)
     &  ,  ZDBSL(KLON,NINT,KLEV*2)
     &  ,  ZGA(KLON,8,2,KLEV), ZGB(KLON,8,2,KLEV)
     &  ,  ZGASUR(KLON,8,2)   , ZGBSUR(KLON,8,2)
     &  ,  ZGATOP(KLON,8,2)   , ZGBTOP(KLON,8,2)

!     ------------------------------------------------------------------

!*         2.    COMPUTES PLANCK FUNCTIONS
!                -------------------------


      CALL LWB ( KIDIA,KFDIA,KLON,KLEV,KMODE,KFLUX,KRAD
     & , PDT0,PTAVE,PTL
     & , ZB,PBINT,PBSUI,ZBSUR,ZBTOP,ZDBSL
     & , ZGA,ZGB,ZGASUR,ZGBSUR,ZGATOP,ZGBTOP     )

!     ------------------------------------------------------------------

!*         3.    PERFORMS THE VERTICAL INTEGRATION
!                ---------------------------------


      CALL LWV ( KIDIA,KFDIA,KLON,KLEV,KMODE,KFLUX,KRAD,NUAER,NTRAER
     &  , KLIM
     &  , PABCU,ZB,PBINT,PBSUI,ZBSUR,ZBTOP,ZDBSL,PEMIS,PPMB,PTAVE
     &  , ZGA,ZGB,ZGASUR,ZGBSUR,ZGATOP,ZGBTOP
     &  , PCNTRB,PCTS,PCOLC,PFLUC                     )

      DO JK = 1 , KLEV+1
        DO JL = KIDIA,KFDIA
          PFDN(JL,JK) = PFLUC(JL,2,JK)
          PFUP(JL,JK) = PFLUC(JL,1,JK)
        ENDDO
      ENDDO


      DO JKL = 1 , KLEV
        JK = KLEV+1 - JKL
        DO JL = KIDIA,KFDIA
          ZDFNET = PFLUC(JL,1,JK+1) + PFLUC(JL,2,JK+1)
     &     -PFLUC(JL,1,JK  ) - PFLUC(JL,2,JK  )
          PCOLC(JL,JK) = RCDAY * ZDFNET / PDP(JL,JKL)
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE LWBV
