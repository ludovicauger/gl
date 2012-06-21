      SUBROUTINE SUEHEL(KSTEP)

!**** *SUEHEL*   - Initialize the solver of the Helmholz equation
!                             for ALADIN

!     Purpose.    Initialize the solver of the Helmholz equation
!     --------    in the semi-implicit for ALADIN

!**   Interface.
!     ----------
!        *CALL* *SUEHEL

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------
!        COMMON YOMDYN

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        ALADIN/MICECO

!     Modifications.
!     --------------
!        Original : 92-04-24
!        Modification :
!                   95-02-06
!                   96-02-01 A. Horanyi, reordering of spectral arrays
!                   98-01-13 R. El Khatib no computations if NFLEVG=1
!        Modified : 98-11-21 R. El Khatib set BACK NCPLM, NPME as global adresses
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG   ,NUMP
      USE YOMDYN   , ONLY : SIALPH   ,SILNPR   ,SIB      ,TDT      ,
     &            BETADT   ,SITR     ,SITIME   ,VESL     ,XIDT
      USE YEMDYN   , ONLY : SIEHEL
      USE YOMLAP   , ONLY : MYMS
      USE YEMLAP   , ONLY : NCPLM    ,RLEPDIN  ,RLEPDIM  ,NPME
      USE YOMLUN   , ONLY : NULOUT
      USE YOMGEM   , ONLY : RSTRET
      USE YOMCT0   , ONLY : LSLAG    ,LTWOTL   ,LNHDYN
      USE YOMCST   , ONLY : RG       ,RD       ,RCPD     ,RCVD

      IMPLICIT LOGICAL(L)

      REAL ZWORK(2*NFLEVG)
      REAL Z3D1 (NFLEVG,NFLEVG), Z3D2 (NFLEVG,NFLEVG)
      REAL ZSII (NFLEVG,NFLEVG), ZSIL (NFLEVG,NFLEVG)
      REAL ZSIT (NFLEVG,NFLEVG)
!      ----------------------------------------------------------------

!*       1.    INITIALIZE HELMHOLTZ EQUATION SOLVER.
!              -------------------------------------



      IF(SITIME.NE.TDT) THEN
        SITIME=TDT
        IF (NFLEVG.GT.1) THEN
          WRITE(NULOUT,'('' COMPUTES INVERSE HELMHOLTZ EQUATION '')')
          WRITE(NULOUT,*) ' SUEHEL * RSTRET = ',RSTRET,'KSTEP=',KSTEP
          ZEPS=1.E-50
          IF (LSLAG) THEN
            IF (LTWOTL) THEN
              ZBETADT=(1.+VESL)*(1.+XIDT)
            ELSE
              ZBETADT=(1.+VESL)*BETADT
            ENDIF
          ELSE
            ZBETADT=BETADT
          ENDIF
          IF(.NOT.LNHDYN) THEN
            DO JMLOC=1,NUMP
              IM=MYMS(JMLOC)
              DO JN=0,NCPLM(IM)-1
                IN=NPME(IM)+JN
                DO JL1=1,NFLEVG
                  DO JL2=1,NFLEVG
                    ZDIAG=1.-MIN(ABS(REAL(JL1-JL2)),1.)
                    SIEHEL(JL1,JL2,IN)=ZDIAG-SIB(JL1,JL2)
     &               *RLEPDIM(IN)*(ZBETADT*RSTRET*SITIME*.5)**2
                  ENDDO
                ENDDO
                CALL MINV(SIEHEL(1,1,IN),NFLEVG,NFLEVG
     &           ,ZWORK,ZDET,ZEPS,0,1)
              ENDDO
            ENDDO

          ELSE

            DO JLEV=1,NFLEVG
              DO JLON=1,NFLEVG
                ZSII(JLON,JLEV)=1.-MIN(ABS(REAL(JLON-JLEV)),1.)
              ENDDO
            ENDDO

            CALL SEVE(1,NFLEVG,ZSII,ZSIL,NFLEVG)

            DO JL1  = 1, NFLEVG
              DO JL2  = 1, NFLEVG
                Z3D1(JL1,JL2) = 0.
              ENDDO
            ENDDO
            DO JL1  = 2, NFLEVG
              Z3D1(JL1,JL1) = SILNPR(JL1)-2.*SIALPH(JL1)
            ENDDO

!* Tridiagonal matrix L'(delta-2*alpha)  --->  ZSIT

            CALL SEVE(1,NFLEVG,Z3D1,Z3D2,NFLEVG)

            DO JL1 = 1, NFLEVG
              DO JL2 = 1, NFLEVG
                ZSIT(JL1,JL2) = Z3D2(JL1,JL2) + ZSII(JL1,JL2)
                Z3D1(JL1,JL2) = 0.
              ENDDO
            ENDDO

            ZBT2 = (ZBETADT*SITIME*.5)**2
            ZC2  = RD*SITR*RCPD/RCVD
            ZBTC2= ZBT2*ZC2
            ZN2  = RG*RG/(SITR*RCPD)
            ZRH2 = RG*RG/(SITR*SITR*RD*RD)
            ZM2  = RSTRET*RSTRET

            DO JMLOC=1,NUMP
              IM=MYMS(JMLOC)
              DO JN=0,NCPLM(IM)-1
                IN=NPME(IM)+JN
  
                DO JL1 = 1, NFLEVG
                  Z3D1(JL1,JL1)=ZSII(JL1,JL1)-ZBTC2*ZM2*RLEPDIM(IN)
                ENDDO

                DO JL1 = 1, NFLEVG
                  DO JL2 = 1, NFLEVG
                    Z3D2(JL1,JL2) = ZSIT(JL1,JL2)*ZBT2*ZBTC2*ZM2*ZN2*
     &               RLEPDIN(IN)
                  ENDDO
                ENDDO

                DO JL1=1,NFLEVG
                  DO JL2=1,NFLEVG
                    SIEHEL(JL1,JL2,IN) = Z3D1(JL1,JL2) -
     &               ZSIL(JL1,JL2)*ZBTC2*ZRH2-Z3D2(JL1,JL2)

                  ENDDO
                ENDDO

                CALL MINV(SIEHEL(1,1,IN),NFLEVG,NFLEVG,ZWORK,ZDET,
     &           ZEPS,0,1)
  
              ENDDO
            ENDDO
          ENDIF
        ENDIF

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUEHEL
