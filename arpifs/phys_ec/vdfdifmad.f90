      SUBROUTINE VDFDIFMAD (KIDIA, KFDIA, KLON, KLEV, KTOP,
     &                      PTMST ,PUM15 ,PVM15  ,PAPHM15 , PCFM5, 
     &                      PVOM5 ,PVOL5 ,PUDIF5 ,PVDIF5  ,
     &                      PUM1  ,PVM1  ,PAPHM1 ,PCFM    , 
     &                      PVOM  ,PVOL  ,PUDIF  ,PVDIF)
!     ------------------------------------------------------------------

!**   *VDFDIFMAD* - DOES THE IMPLICIT CALCULATION FOR MOMENTUM DIFFUSION
!                   (Adjoint)

!     J.F. MAHFOUF          E.C.M.W.F.    11/02/96

!     adapted from

!     DERIVED FROM VDIFF (CY34) BY
!     A.C.M. BELJAARS       E.C.M.W.F.    10-11-89

!     PURPOSE
!     -------

!     SOLVE TRIDIAGONAL MATRICES FOR MOMENTUM DIFFUSION

!     INTERFACE
!     ---------

!     *VDFDIFMAD* IS CALLED BY *VDFMAINAD*

!     INPUT PARAMETERS (INTEGER):

!     *KIDIA*        START POINT
!     *KFDIA*        END POINT
!     *KLEV*         NUMBER OF LEVELS
!     *KLON*         NUMBER OF GRID POINTS PER PACKET
!     *KTOP*         INDEX FOR BOUNDARY LAYER TOP


!     INPUT PARAMETERS (REAL):

!     *PUM15*        X-VELOCITY COMPONENT AT T-1 (Trajectory)
!     *PVM15*        Y-VELOCITY COMPONENT AT T-1 (Trajectory)
!     *PAPHM15*      PRESSURE AT T-1             (Trajectory)
!     *PCFM5*        PROP.TO EXCH.COEFF. FOR MOMENTUM (C,K-STAR IN DOC.)
!                                                (Trajectory)
!     *PVOM5*        U-TENDENCY                  (Trajectory)
!     *PVOL5*        V-TENDENCY                  (Trajectory)

!     *PTMST*        DOUBLE TIME STEP (SINGLE AT 1TH STEP)
!     *PUM1*         X-VELOCITY COMPONENT AT T-1
!     *PVM1*         Y-VELOCITY COMPONENT AT T-1
!     *PAPHM1*       PRESSURE AT T-1
!     *PCFM*         PROP.TO EXCH.COEFF. FOR MOMENTUM (C,K-STAR IN DOC.)
!     *PVOM*         U-TENDENCY
!     *PVOL*         V-TENDENCY



!     OUTPUT PARAMETERS (REAL):

!     *PUDIF5*       U-DOUBLE-TILDE DEVIDED BY ALFA (Trajectory)
!     *PVDIF5*       V-DOUBLE-TILDE DEVIDED BY ALFA (Trajectory)

!     *PUDIF*        U-DOUBLE-TILDE DEVIDED BY ALFA
!     *PVDIF*        V-DOUBLE-TILDE DEVIDED BY ALFA


!     METHOD
!     ------

!     *LU*-DECOMPOSITION AND BACK SUBSTITUTION IN ONE DOWNWARD SCAN
!     AND ONE UPWARD SCAN.

!     ------------------------------------------------------------------

      USE YOEVDF   , ONLY : RVDIFTS

      REAL   PUM15(KLON,KLEV)  ,PVM15(KLON,KLEV) ,PAPHM15(KLON,KLEV+1),
     &       PCFM5(KLON ,KLEV) ,PVOM5(KLON,KLEV) ,PVOL5(KLON,KLEV)   ,
     &       PUDIF5(KLON,KLEV) ,PVDIF5(KLON,KLEV)

      REAL   PUM1(KLON,KLEV) ,PVM1(KLON,KLEV) ,PAPHM1(KLON,KLEV+1),
     &       PCFM(KLON ,KLEV) ,PVOM(KLON,KLEV) ,PVOL(KLON,KLEV)   ,
     &       PUDIF(KLON,KLEV) ,PVDIF (KLON,KLEV)

!*    LOCAL STORAGE
!     ----- -------

      REAL  ZTCOE (KLON), ZEBSM (KLON,KLEV)
      REAL  ZTCOE5(KLON), ZEBSM5(KLON,KLEV)

!*    EXTRA LOCAL STORAGE FOR TRAJECTORY
!     ----- ----- ------- --- ----------

      REAL ZTCOE55   (KLON,KLEV), ZQDP55   (KLON,KLEV),
     &     ZDISC55   (KLON,KLEV), ZUDIF55A (KLON,KLEV),
     &     ZVDIF55A  (KLON,KLEV), ZUDIF55B (KLON,KLEV),
     &     ZVDIF55B  (KLON,KLEV), ZUDIF55C (KLON,KLEV),         
     &     ZVDIF55C  (KLON,KLEV), ZFAC55   (KLON,KLEV)


      ZTPFAC2 = 1./RVDIFTS
      ILEVM1 = -1+KLEV
      ITOPP1 = 1+KTOP

!---------------------------------------------------------------------------

!                -------- TRAJECTORY COMPUTATIONS --------      

!---------------------------------------------------------------------------

!*         1.1     SETTING OF RIGHT HAND SIDES.

      DO JK = KTOP, KLEV
        DO JL = KIDIA, KFDIA
          PUDIF5(JL,JK) = ZTPFAC2*PUM15(JL,JK)+PTMST*PVOM5(JL,JK)
          PVDIF5(JL,JK) = ZTPFAC2*PVM15(JL,JK)+PTMST*PVOL5(JL,JK)
        ENDDO
      ENDDO

!*         1.2     TOP LAYER ELIMINATION.


      DO JL = KIDIA, KFDIA
        ZTCOE5(JL) = PCFM5(JL,KTOP)
        ZTCOE55 (JL,KTOP) = ZTCOE5(JL)
        ZQDP5 = 1./(PAPHM15(JL,ITOPP1)-PAPHM15(JL,KTOP))
        ZQDP55 (JL,KTOP) = ZQDP5
        ZDISC5 = 1./(1.+PCFM5(JL,KTOP)*ZQDP5)
        ZDISC55 (JL,KTOP) = ZDISC5  
        ZEBSM5(JL,KTOP) = ZDISC5*(PCFM5(JL,KTOP)*ZQDP5)
        ZUDIF55A (JL,KTOP) = PUDIF5(JL,KTOP)
        PUDIF5(JL,KTOP) = ZDISC5*PUDIF5(JL,KTOP)
        ZVDIF55A (JL,KTOP) = PVDIF5(JL,KTOP)
        PVDIF5(JL,KTOP) = ZDISC5*PVDIF5(JL,KTOP)
      ENDDO

!*         1.3     ELIMINATION FOR MIDDLE LAYERS.


      DO JK = ITOPP1, ILEVM1
        DO JL = KIDIA, KFDIA
          ZQDP5 = 1./(PAPHM15(JL,JK+1)-PAPHM15(JL,JK))
          ZQDP55 (JL,JK) = ZQDP5
          ZTCOE55 (JL,JK) = ZTCOE5(JL)
          ZFAC5 = ZTCOE5(JL)*ZQDP5
          ZFAC55 (JL,JK) = ZFAC5
          ZTCOE5(JL) = PCFM5(JL,JK)
          ZDISC5 =
     &     1./(1.+ZFAC5*(1.-ZEBSM5(JL,JK-1))+PCFM5(JL,JK)*ZQDP5)
          ZDISC55 (JL,JK) = ZDISC5
          ZEBSM5(JL,JK) = ZDISC5*(PCFM5(JL,JK)*ZQDP5)
          ZUDIF55A (JL,JK) = PUDIF5(JL,JK)
          ZUDIF55B (JL,JK-1) = PUDIF5(JL,JK-1)
          PUDIF5(JL,JK) =
     &     ZDISC5*(PUDIF5(JL,JK)+ZFAC5*PUDIF5(JL,JK-1))
          ZVDIF55A (JL,JK) = PVDIF5(JL,JK)
          ZVDIF55B (JL,JK-1) = PVDIF5(JL,JK-1)
          PVDIF5(JL,JK) =
     &     ZDISC5*(PVDIF5(JL,JK)+ZFAC5*PVDIF5(JL,JK-1))
        ENDDO
      ENDDO

!*         1.4     BOTTOM LAYER ELIMINATION.


      DO JL = KIDIA, KFDIA
        ZQDP5 = 1./(PAPHM15(JL,KLEV+1)-PAPHM15(JL,KLEV))
        ZQDP55 (JL,KLEV) = ZQDP5 
        ZTCOE55 (JL,KLEV) = ZTCOE5(JL)
        ZFAC5 = ZTCOE5(JL)*ZQDP5
        ZFAC55 (JL,KLEV) = ZFAC5
        ZDISC5 =
     &   1./(1.+ZFAC5*(1.-ZEBSM5(JL,ILEVM1))+PCFM5(JL,KLEV)*ZQDP5)
        ZDISC55 (JL,KLEV) = ZDISC5
        ZUDIF55A (JL,KLEV) = PUDIF5(JL,KLEV)
        ZUDIF55B (JL,ILEVM1) = PUDIF5(JL,ILEVM1)
        PUDIF5(JL,KLEV) =
     &   ZDISC5*(PUDIF5(JL,KLEV)+ZFAC5*PUDIF5(JL,ILEVM1))
        ZVDIF55A (JL,KLEV) = PVDIF5(JL,KLEV)
        ZVDIF55B (JL,ILEVM1) = PVDIF5(JL,ILEVM1)
        PVDIF5(JL,KLEV) =
     &   ZDISC5*(PVDIF5(JL,KLEV)+ZFAC5*PVDIF5(JL,ILEVM1))
      ENDDO

!*         1.5     BACK-SUBSTITUTION.

      DO JK = ILEVM1, KTOP, -1
        DO JL = KIDIA, KFDIA
          ZUDIF55C (JL,JK+1) = PUDIF5(JL,JK+1)
          PUDIF5(JL,JK) = PUDIF5(JL,JK)+ZEBSM5(JL,JK)*PUDIF5(JL,JK+1)
          ZVDIF55C (JL,JK+1) = PVDIF5(JL,JK+1)
          PVDIF5(JL,JK) = PVDIF5(JL,JK)+ZEBSM5(JL,JK)*PVDIF5(JL,JK+1)
        ENDDO
      ENDDO

!---------------------------------------------------------------------------

!*                -------- ADJOINT COMPUTATIONS --------

!---------------------------------------------------------------------------

!*                            INITIALISATIONS
!                             ---------------

      DO JL=KIDIA,KFDIA
        ZTCOE (JL) = 0.     
      ENDDO

      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
          ZEBSM (JL,JK) = 0.
        ENDDO
      ENDDO     

!*         1.5     BACK-SUBSTITUTION.

      DO JK = KTOP, ILEVM1 
        DO JL = KIDIA, KFDIA
          ZEBSM(JL,JK) = ZEBSM(JL,JK) + PVDIF(JL,JK)*ZVDIF55C(JL,JK+1)
          PVDIF(JL,JK+1) = PVDIF(JL,JK+1) + PVDIF(JL,JK)*ZEBSM5(JL,JK)
          ZEBSM(JL,JK) = ZEBSM(JL,JK) + PUDIF(JL,JK)*ZUDIF55C(JL,JK+1)
          PUDIF(JL,JK+1) = PUDIF(JL,JK+1) + PUDIF(JL,JK)*ZEBSM5(JL,JK)
        ENDDO
      ENDDO

!*         1.4     BOTTOM LAYER ELIMINATION.


      DO JL = KIDIA, KFDIA

        ZDISC = 0.
        ZFAC  = 0.
        ZQDP  = 0.

        ZDISC = ZDISC + PVDIF(JL,KLEV)*
     &   (ZVDIF55A(JL,KLEV)+ZFAC55(JL,KLEV)*ZVDIF55B(JL,ILEVM1))
        ZFAC = ZFAC + PVDIF(JL,KLEV)*
     &   ZDISC55(JL,KLEV)*ZVDIF55B(JL,ILEVM1)
        PVDIF(JL,ILEVM1) = PVDIF(JL,ILEVM1) + PVDIF(JL,KLEV)*
     &   ZDISC55(JL,KLEV)*ZFAC55(JL,KLEV)
        PVDIF(JL,KLEV) = ZDISC55(JL,KLEV)*PVDIF(JL,KLEV) 
        ZDISC = ZDISC + PUDIF(JL,KLEV)*
     &   (ZUDIF55A(JL,KLEV)+ZFAC55(JL,KLEV)*ZUDIF55B(JL,ILEVM1))
        ZFAC = ZFAC + PUDIF(JL,KLEV)*
     &   ZDISC55(JL,KLEV)*ZUDIF55B(JL,ILEVM1)
        PUDIF(JL,ILEVM1) = PUDIF(JL,ILEVM1) + PUDIF(JL,KLEV)* 
     &   ZDISC55(JL,KLEV)*ZFAC55(JL,KLEV)
        PUDIF(JL,KLEV) = ZDISC55(JL,KLEV)*PUDIF(JL,KLEV) 
        PCFM(JL,KLEV) = PCFM(JL,KLEV) - ZDISC*ZQDP55(JL,KLEV)/
     &   (1.+ZFAC55(JL,KLEV)*(1.-ZEBSM5(JL,ILEVM1))+
     &   PCFM5(JL,KLEV)*ZQDP55(JL,KLEV))**2
        ZQDP = ZQDP - ZDISC*PCFM5(JL,KLEV)/
     &   (1.+ZFAC55(JL,KLEV)*(1.-ZEBSM5(JL,ILEVM1))+
     &   PCFM5(JL,KLEV)*ZQDP55(JL,KLEV))**2
        ZFAC = ZFAC - ZDISC*(1.-ZEBSM5(JL,ILEVM1))/
     &   (1.+ZFAC55(JL,KLEV)*(1.-ZEBSM5(JL,ILEVM1))+
     &   PCFM5(JL,KLEV)*ZQDP55(JL,KLEV))**2
        ZEBSM(JL,ILEVM1) = ZEBSM(JL,ILEVM1) + ZDISC*ZFAC55(JL,KLEV)/
     &   (1.+ZFAC55(JL,KLEV)*(1.-ZEBSM5(JL,ILEVM1))+
     &   PCFM5(JL,KLEV)*ZQDP55(JL,KLEV))**2
        ZTCOE(JL) = ZTCOE(JL) + ZFAC*ZQDP55(JL,KLEV)
        ZQDP = ZQDP + ZFAC*ZTCOE55 (JL,KLEV)
        PAPHM1(JL,KLEV+1) = PAPHM1(JL,KLEV+1) - ZQDP/
     &   (PAPHM15(JL,KLEV+1)-PAPHM15(JL,KLEV))**2
        PAPHM1(JL,KLEV) = PAPHM1(JL,KLEV) + ZQDP/
     &   (PAPHM15(JL,KLEV+1)-PAPHM15(JL,KLEV))**2
      ENDDO

!*         1.3     ELIMINATION FOR MIDDLE LAYERS.


      DO JK = ILEVM1, ITOPP1, -1
        DO JL = KIDIA, KFDIA

          ZDISC = 0.
          ZFAC  = 0.
          ZQDP  = 0.

          ZDISC = ZDISC + PVDIF(JL,JK)*
     &     (ZVDIF55A(JL,JK)+ZFAC55(JL,JK)*ZVDIF55B(JL,JK-1))
          PVDIF(JL,JK-1) = PVDIF(JL,JK-1) + PVDIF(JL,JK)*
     &     ZDISC55(JL,JK)*ZFAC55(JL,JK)
          ZFAC = ZFAC + PVDIF(JL,JK)*ZDISC55(JL,JK)*
     &     ZVDIF55B(JL,JK-1)
          PVDIF(JL,JK) = ZDISC55(JL,JK)*PVDIF(JL,JK)
          ZDISC = ZDISC + PUDIF(JL,JK)*
     &     (ZUDIF55A(JL,JK)+ZFAC55(JL,JK)*ZUDIF55B(JL,JK-1))
          PUDIF(JL,JK-1) = PUDIF(JL,JK-1) + PUDIF(JL,JK)*
     &     ZDISC55(JL,JK)*ZFAC55(JL,JK)
          ZFAC = ZFAC + PUDIF(JL,JK)*ZDISC55(JL,JK)*
     &     ZUDIF55B(JL,JK-1)
          PUDIF(JL,JK) = ZDISC55(JL,JK)*PUDIF(JL,JK)
          ZDISC = ZDISC + ZEBSM(JL,JK)*PCFM5(JL,JK)*ZQDP55(JL,JK)
          PCFM(JL,JK) = PCFM(JL,JK) + ZEBSM(JL,JK)*ZDISC55(JL,JK)*
     &     ZQDP55(JL,JK)
          ZQDP = ZQDP + ZEBSM(JL,JK)*PCFM5(JL,JK)*ZDISC55(JL,JK)
          ZEBSM(JL,JK) = 0.
          PCFM(JL,JK) = PCFM(JL,JK) - ZDISC*ZQDP55(JL,JK)/
     &     (1.+ZFAC55(JL,JK)*(1.-ZEBSM5(JL,JK-1))+
     &     PCFM5(JL,JK)*ZQDP55(JL,JK))**2
          ZQDP = ZQDP - ZDISC*PCFM5(JL,JK)/ 
     &     (1.+ZFAC55(JL,JK)*(1.-ZEBSM5(JL,JK-1))+
     &     PCFM5(JL,JK)*ZQDP55(JL,JK))**2
          ZFAC = ZFAC - ZDISC*(1.-ZEBSM5(JL,JK-1))/
     &     (1.+ZFAC55(JL,JK)*(1.-ZEBSM5(JL,JK-1))+
     &     PCFM5(JL,JK)*ZQDP55(JL,JK))**2
          ZEBSM(JL,JK-1) = ZEBSM(JL,JK-1) + ZDISC*ZFAC55(JL,JK)/
     &     (1.+ZFAC55(JL,JK)*(1.-ZEBSM5(JL,JK-1))+
     &     PCFM5(JL,JK)*ZQDP55(JL,JK))**2
          PCFM(JL,JK) =  PCFM(JL,JK) + ZTCOE(JL)
          ZTCOE(JL) = 0.
          ZTCOE(JL) = ZTCOE(JL) + ZFAC*ZQDP55(JL,JK)
          ZQDP = ZQDP + ZFAC*ZTCOE55 (JL,JK) 
          PAPHM1(JL,JK+1) = PAPHM1(JL,JK+1) - ZQDP/
     &     (PAPHM15(JL,JK+1)-PAPHM15(JL,JK))**2
          PAPHM1(JL,JK  ) = PAPHM1(JL,JK  ) + ZQDP/
     &     (PAPHM15(JL,JK+1)-PAPHM15(JL,JK))**2
        ENDDO
      ENDDO

!*         1.2     TOP LAYER ELIMINATION.


      DO JL = KIDIA, KFDIA

        ZDISC = 0.
        ZQDP  = 0.

        ZDISC = ZDISC + PVDIF(JL,KTOP)*ZVDIF55A(JL,KTOP)
        PVDIF(JL,KTOP) = ZDISC55(JL,KTOP)*PVDIF(JL,KTOP)  
        ZDISC = ZDISC + PUDIF(JL,KTOP)*ZUDIF55A(JL,KTOP)
        PUDIF(JL,KTOP) = ZDISC55(JL,KTOP)*PUDIF(JL,KTOP)
        ZDISC = ZDISC +  ZEBSM(JL,KTOP)*PCFM5(JL,KTOP)*ZQDP55(JL,KTOP)
        PCFM(JL,KTOP) = PCFM(JL,KTOP) + ZEBSM(JL,KTOP)*ZQDP55(JL,KTOP)*
     &   ZDISC55(JL,KTOP) 
        ZQDP = ZQDP + ZEBSM(JL,KTOP)*PCFM5(JL,KTOP)*ZDISC55(JL,KTOP)
        ZEBSM(JL,KTOP) = 0.
        PCFM(JL,KTOP) = PCFM(JL,KTOP) - ZDISC*ZQDP55(JL,KTOP)/
     &   (1.+PCFM5(JL,KTOP)*ZQDP55(JL,KTOP))**2
        ZQDP = ZQDP - ZDISC*PCFM5(JL,KTOP)/
     &   (1.+PCFM5(JL,KTOP)*ZQDP55(JL,KTOP))**2
        PAPHM1(JL,ITOPP1) = PAPHM1(JL,ITOPP1) - ZQDP/
     &   (PAPHM15(JL,ITOPP1)-PAPHM15(JL,KTOP))**2
        PAPHM1(JL,KTOP  ) = PAPHM1(JL,KTOP  ) + ZQDP/
     &   (PAPHM15(JL,ITOPP1)-PAPHM15(JL,KTOP))**2
        PCFM(JL,KTOP) = PCFM(JL,KTOP) + ZTCOE(JL)
        ZTCOE(JL) = 0.
      ENDDO

!*         1.1     SETTING OF RIGHT HAND SIDES.

      DO JK = KTOP, KLEV
        DO JL = KIDIA, KFDIA
          PVM1(JL,JK) = PVM1(JL,JK) + PVDIF(JL,JK)*ZTPFAC2
          PVOL(JL,JK) = PVOL(JL,JK) + PVDIF(JL,JK)*PTMST
          PVDIF(JL,JK) = 0.
          PUM1(JL,JK) = PUM1(JL,JK) + PUDIF(JL,JK)*ZTPFAC2
          PVOM(JL,JK) = PVOM(JL,JK) + PUDIF(JL,JK)*PTMST
          PUDIF(JL,JK) = 0.
        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE VDFDIFMAD



