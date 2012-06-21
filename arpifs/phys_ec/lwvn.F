      SUBROUTINE LWVN ( KIDIA,KFDIA,KLON,KLEV,KUAER,KTRAER
     &  , PABCU,PDBSL,PGA,PGB
     &  , PADJD,PADJU,PCNTRB,PDBDT                              )

!**** *LWVN*   - L.W., VERTICAL INTEGRATION, NEARBY LAYERS

!     PURPOSE.
!     --------
!           CARRIES OUT THE VERTICAL INTEGRATION ON NEARBY LAYERS
!           TO GIVE LONGWAVE FLUXES OR RADIANCES

!**   INTERFACE.
!     ----------

!        EXPLICIT ARGUMENTS :
!        --------------------
!     ==== INPUTS ===
! PABCU : (KLON,NUA,3*KLEV+1); ABSORBER AMOUNTS
! PDBSL  : (KLON,KLEV*2)     ; SUB-LAYER PLANCK FUNCTION GRADIENT
! PGA, PGB                     ; PADE APPROXIMANTS
!     ==== OUTPUTS ===
! PADJ.. : (KLON,KLEV+1)     ; CONTRIBUTION OF ADJACENT LAYERS
! PCNTRB : (KLON,KLEV+1,KLEV+1); CLEAR-SKY ENERGY EXCHANGE MATRIX
! PDBDT  : (KLON,NUA,KLEV)   ; LAYER PLANCK FUNCTION GRADIENT

!        IMPLICIT ARGUMENTS :   NONE
!        --------------------

!     METHOD.
!     -------

!          1. PERFORMS THE VERTICAL INTEGRATION CORRESPONDING TO THE
!     CONTRIBUTIONS OF THE ADJACENT LAYERS USING A GAUSSIAN QUADRATURE

!     EXTERNALS.
!     ----------

!          *LWTT*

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
!-----------------------------------------------------------------------

      USE YOMCST   , ONLY : R
      USE YOELW    , ONLY : NINT     ,NTRA     ,NUA      ,NG1      ,
     &            NG1P1    ,WG1

      IMPLICIT LOGICAL (L)

!-----------------------------------------------------------------------

!*       0.1   ARGUMENTS
!              ---------


      REAL PABCU(KLON,NUA,3*KLEV+1)
     &  ,  PDBSL(KLON,NINT,KLEV*2)
     &  , PGA(KLON,8,2,KLEV) , PGB(KLON,8,2,KLEV)

      REAL PADJD(KLON,KLEV+1), PADJU(KLON,KLEV+1)
     &  ,  PCNTRB(KLON,KLEV+1,KLEV+1)
     &  ,  PDBDT(KLON,NINT,KLEV)

!-----------------------------------------------------------------------

!*       0.2   LOCAL ARRAYS
!              ------------

      INTEGER ITX(KLON)

      REAL ZGLAYD(KLON),ZGLAYU(KLON)
     &  ,  ZTT(KLON,NTRA), ZTT1(KLON,NTRA), ZTT2(KLON,NTRA)
     &  ,  ZUU(KLON,NUA)

!-----------------------------------------------------------------------

!*         1.    INITIALIZATION
!                --------------


!*         1.1     INITIALIZE LAYER CONTRIBUTIONS
!                  ------------------------------


      DO JK = 1 , KLEV+1
        DO JL = KIDIA,KFDIA
          PADJD(JL,JK) = 0.
          PADJU(JL,JK) = 0.
        ENDDO
      ENDDO

!*         1.2     INITIALIZE TRANSMISSION FUNCTIONS
!                  ---------------------------------


      DO JA = 1 , NTRA
        DO JL = KIDIA,KFDIA
          ZTT (JL,JA) = 1.0
          ZTT1(JL,JA) = 1.0
          ZTT2(JL,JA) = 1.0
        ENDDO
      ENDDO

      DO JA = 1 , NUA
        DO JL = KIDIA,KFDIA
          ZUU(JL,JA) = 0.
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

!*         2.      VERTICAL INTEGRATION
!                  --------------------



!*         2.1     CONTRIBUTION FROM ADJACENT LAYERS
!                  ---------------------------------


      DO JK = 1 , KLEV

!*         2.1.1   DOWNWARD LAYERS
!                  ---------------


        IM12 = 2 * (JK - 1)
        IND = (JK - 1) * NG1P1 + 1
        IXD = IND
        INU = JK * NG1P1 + 1
        IXU = IND

        DO JL = KIDIA,KFDIA
          ZGLAYD(JL) = 0.
          ZGLAYU(JL) = 0.
        ENDDO

        DO JG = 1 , NG1
          IBS = IM12 + JG
          IDD = IXD + JG
          DO JA = 1 , KUAER
            DO JL = KIDIA,KFDIA
              ZUU(JL,JA) = PABCU(JL,JA,IND) - PABCU(JL,JA,IDD)
            ENDDO
          ENDDO


          CALL LWTT ( KIDIA,KFDIA,KLON
     &     , PGA(1,1,1,JK), PGB(1,1,1,JK), ZUU, ZTT )

          DO JL = KIDIA,KFDIA
            ZWTR=PDBSL(JL,1,IBS)*ZTT(JL,1)          *ZTT(JL,10)
     &       +PDBSL(JL,2,IBS)*ZTT(JL,2)*ZTT(JL,7)*ZTT(JL,11)
     &       +PDBSL(JL,3,IBS)*ZTT(JL,4)*ZTT(JL,8)*ZTT(JL,12)
     &       +PDBSL(JL,4,IBS)*ZTT(JL,5)*ZTT(JL,9)*ZTT(JL,13)
     &       +PDBSL(JL,5,IBS)*ZTT(JL,3)          *ZTT(JL,14)
     &       +PDBSL(JL,6,IBS)*ZTT(JL,6)          *ZTT(JL,15)
            ZGLAYD(JL)=ZGLAYD(JL)+ZWTR*WG1(JG)
          ENDDO

!*         2.1.2   DOWNWARD LAYERS
!                  ---------------


          IMU = IXU + JG
          DO JA = 1 , KUAER
            DO JL = KIDIA,KFDIA
              ZUU(JL,JA) = PABCU(JL,JA,IMU) - PABCU(JL,JA,INU)
            ENDDO
          ENDDO


          CALL LWTT ( KIDIA,KFDIA,KLON
     &     , PGA(1,1,1,JK), PGB(1,1,1,JK), ZUU, ZTT )

          DO JL = KIDIA,KFDIA
            ZWTR=PDBSL(JL,1,IBS)*ZTT(JL,1)          *ZTT(JL,10)
     &       +PDBSL(JL,2,IBS)*ZTT(JL,2)*ZTT(JL,7)*ZTT(JL,11)
     &       +PDBSL(JL,3,IBS)*ZTT(JL,4)*ZTT(JL,8)*ZTT(JL,12)
     &       +PDBSL(JL,4,IBS)*ZTT(JL,5)*ZTT(JL,9)*ZTT(JL,13)
     &       +PDBSL(JL,5,IBS)*ZTT(JL,3)          *ZTT(JL,14)
     &       +PDBSL(JL,6,IBS)*ZTT(JL,6)          *ZTT(JL,15)
            ZGLAYU(JL)=ZGLAYU(JL)+ZWTR*WG1(JG)
          ENDDO

        ENDDO

        DO JL = KIDIA,KFDIA
          PADJD(JL,JK) = ZGLAYD(JL)
          PCNTRB(JL,JK,JK+1) = ZGLAYD(JL)
          PADJU(JL,JK+1) = ZGLAYU(JL)
          PCNTRB(JL,JK+1,JK) = ZGLAYU(JL)
          PCNTRB(JL,JK  ,JK) = 0.0
        ENDDO

      ENDDO

      DO JK = 1 , KLEV
        JK2 = 2 * JK
        JK1 = JK2 - 1
        DO JNU = 1 , NINT
          DO JL = KIDIA,KFDIA
            PDBDT(JL,JNU,JK) = PDBSL(JL,JNU,JK1) + PDBSL(JL,JNU,JK2)
          ENDDO
        ENDDO
      ENDDO

      RETURN

!-----------------------------------------------------------------------
!                       FORMATS
!                       -------

 884  FORMAT (1X,F7.2,18F6.1,F7.2)
 886  FORMAT (1X,20I5)
 888  FORMAT (1X,13E9.2)
 890  FORMAT (1X,2I4,13F9.2)

      END SUBROUTINE LWVN
