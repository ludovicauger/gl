      SUBROUTINE SUHEG


      USE YOMDIM   , ONLY : NFLEVG   ,NSMAX
      USE YOMCT0   , ONLY : LSLAG    ,LTWOTL   ,LSIDG
      USE YOMDYN   , ONLY : SCGMAP   ,SIVP     ,SIHEG    ,SIHEG2   ,
     &            TDT      ,BETADT   ,SITIME   ,VESL     ,XIDT
      USE YOMLAP   , ONLY : NSE0     ,RLAPDI   ,RLAPIN
      USE YOMLUN   , ONLY : NULOUT

#ifdef DOC

!**** *SUHEG*   - Initialize the solver of the Helmholz equation

!     Purpose.    Initialize the solver of the Helmholz equation
!     --------    in the semi-implicit, in case of stretching and
!                 use of geographical divergence (LSIDG=.T.).

!**   Interface.
!     ----------
!        *CALL* *SUHEG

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
!          Calls SUHER, SUHES, SUHEGB1.
!          Called by SUDYN.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        K. YESSAD (OCTOBER 1993)

!     Modifications.
!     --------------
!       M. Tolstykh 31-08-94  Variable decentering option for semi-Lag. scheme
!       K. YESSAD (MARCH 1995):
!          - Optimisation in case of variable decentering.
!          - Remove of IMSL routines.
!          - As precaution put 0 in Helmholtz operators before computations
!            in order to replace uninitialised parts of them by zeros.
!       L. Isaksen 05-05-96  NFLEV --> NFLEVG
!       Modified OCT 1996 by K. YESSAD: removal of variable uncentering.
!       C. Temperton 97-02-24: modified first timestep when XIDT>0

!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)


!     LOCAL:
      REAL ZD(NFLEVG,0:NSMAX)
      REAL ZE(NFLEVG,0:NSMAX)
      REAL ZF(NFLEVG,0:NSMAX)
      REAL ZES(NFLEVG,0:NSMAX)
      REAL ZFS(NFLEVG,0:NSMAX)
!      ----------------------------------------------------------------

      IF(SITIME.NE.TDT)THEN

        WRITE(NULOUT,*) ' SUHEG: COMPUTES HELMHOLTZ EQUATION OPERATOR'
     &                  ,' IN CASE OF SEMI-IMPLICIT SCHEME IN NOT'
     &                  ,' REDUCED DIVERGENCE (LSIDG=.T.).'
        SITIME=TDT

!*       1.    INITIALIZE HELMHOLTZ EQUATION SOLVER IF CONSTANT DECENTERING.
!              -------------------------------------------------------------


        WRITE(NULOUT,*) '        CONSTANT DECENTERING.'

        ILUX=(NSMAX+1)*(NSMAX+2)/2

        IF (LSLAG) THEN
          IF (LTWOTL) THEN
            ZBETADT=(1.+VESL)*(1.+XIDT)
          ELSE
            ZBETADT=(1.+VESL)*BETADT
          ENDIF
        ELSE
          ZBETADT=BETADT
        ENDIF

        DO JL=1,NFLEVG
          DO JSE=1,NSMAX+1
            SIHEG2(JL,JSE,2)=0.
            SIHEG2(JL,JSE,3)=0.
          ENDDO
        ENDDO

        DO JL=1,NFLEVG
          DO JSE=1,ILUX
            SIHEG(JL,JSE,1)=0.
            SIHEG(JL,JSE,2)=0.
            SIHEG(JL,JSE,3)=0.
          ENDDO
        ENDDO

        IS0=NSE0(0)
        DO JL=1,NFLEVG
          DO JN=0,NSMAX
            ISE=IS0+JN+1
            ZD(JL,JN)=1.
     &       -SIVP(JL)*RLAPDI(JN)*SCGMAP(ISE,1)*(ZBETADT*SITIME*.5)**2
          ENDDO
          DO JN=0,NSMAX-1
            ISE=IS0+JN+1
            ZE(JL,JN)=-SIVP(JL)*RLAPDI(JN+1)*SCGMAP(ISE,2)
     &       *(ZBETADT*SITIME*.5)**2
            ZES(JL,JN)=-SIVP(JL)*RLAPDI(JN)*SCGMAP(ISE,2)
     &       *(ZBETADT*SITIME*.5)**2
          ENDDO
          DO JN=0,NSMAX-2
            ISE=IS0+JN+1
            ZF(JL,JN)=-SIVP(JL)*RLAPDI(JN+2)*SCGMAP(ISE,3)
     &       *(ZBETADT*SITIME*.5)**2
            ZFS(JL,JN)=-SIVP(JL)*RLAPDI(JN)*SCGMAP(ISE,3)
     &       *(ZBETADT*SITIME*.5)**2
          ENDDO
        ENDDO
        CALL SUHER(NSMAX+1,NFLEVG,NFLEVG,ZD(1,0),ZE(1,0),ZES(1,0)
     &           ,ZF(1,0),ZFS(1,0),SIHEG(1,IS0+1,1),SIHEG(1,IS0+1,2)
     &           ,SIHEG(1,IS0+1,3),SIHEG2(1,1,2),SIHEG2(1,1,3))

        DO JM=1,NSMAX
          IS0=NSE0(JM)
          DO JL=1,NFLEVG
            DO JN=JM,NSMAX
              ISE=IS0+JN+1-JM
              ZD(JL,JN)=RLAPIN(JN)
     &         -SIVP(JL)*SCGMAP(ISE,1)*(ZBETADT*SITIME*.5)**2
              ZE(JL,JN)=-SIVP(JL)*SCGMAP(ISE,2)*(ZBETADT*SITIME*.5)**2
              ZF(JL,JN)=-SIVP(JL)*SCGMAP(ISE,3)*(ZBETADT*SITIME*.5)**2
            ENDDO
          ENDDO
          CALL SUHES(NSMAX+1-JM,NFLEVG,NFLEVG,ZD(1,JM),ZE(1,JM),ZF(1,JM)
     &     ,SIHEG(1,IS0+1,1),SIHEG(1,IS0+1,2),SIHEG(1,IS0+1,3))
        ENDDO

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUHEG
