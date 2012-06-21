      SUBROUTINE MOPRJMAD(PVDTR,PC,PB,PUP,PDIAG,PLOW,PFQ,PFP,KVMOD,
     &                    KVMODPP,KMODE,KSPACE)


      USE YOMCT0   , ONLY : LMESSP
      USE YOMDIM   , ONLY : NCMAX    ,NCPEC    ,NCPEC2   ,NUMCP
      USE YOMLAP   , ONLY : NACM0    ,MYMS
      USE YOMNMIA  , ONLY : NVMODF   ,NVMODF1  ,NVMODF2  ,NVMODM   ,
     &            NVMODJB  ,LFLTBAL
      USE YOMMUL   , ONLY : N
      USE YOMMP    , ONLY : MYSETV   ,NVMODIST

#ifdef DOC

!**** *MOPRJMAD* 

!     PURPOSE.   MULTI-TASKING MOPRJ
!     --------

!**   INTERFACE.
!     ----------
!        *CALL* *MOPRJMAD(PVDTR,PC,PB,PUP,PDIAG,PLOW,PFQ,PFP,KMODE,
!    S                    KSPACE)

!        EXPLICIT ARGUMENTS :
!        --------------------
!           PVDTR - INPUT/OUTPUT
!           PC    - INPUT
!           PB    - INPUT
!           PUP   - INPUT
!           PDIAG - INPUT
!           PLOW  - INPUT
!           PFQ   - INPUT
!           PFP   - INPUT
!           KMODE - INPUT 
!           KSPACE- INPUT

!        IMPLICIT ARGUMENTS :
!        --------------------

!     METHOD.   NONE
!     -------

!     EXTERNALS.  MOPRJAD  - PROJECTION
!     ----------  ABOR1  - Self explanatory

!     AUTHOR.
!     -------
!        MATS HAMRUD AND ERIK ANDERSSON         *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL     : 94-05-17
!        Lars Isaksen : 95-01-11 Macro tasked over waves and modes
!        Lars Isaksen : 95-06-06 Reordering of spectral arrays, and
!                                change interface to PFP and PFQ
!        Lars Isaksen : 96-02-20 Adapted for Message Passing
!        F.   Veerse  : 97-11-18 Dimensions of ZVORI,ZDIVI,ZHGTI
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
      REAL PVDTR(NCPEC2,KVMODPP,3)
      REAL PC(NCPEC2,NVMODM),PDIAG(NCPEC2,NVMODM)
      REAL PFP(NCPEC),PFQ(NCPEC)
      REAL PB(NCPEC2),PLOW(NCPEC2),PUP(NCPEC2)

      REAL ZVORI(2*(NCMAX+1)),ZDIVI(2*(NCMAX+1)),ZHGTI(2*(NCMAX+1))

      IF (LFLTBAL) THEN
        IVMOD2 = NVMODJB
        IVMOD  = NVMODF
      ELSE
        IVMOD2 = KVMOD
        IVMOD  = KVMOD
      ENDIF
      IF (LMESSP) THEN
        IVMOD2P=KVMODPP
      ELSE
        IVMOD2P=IVMOD2
      ENDIF

!        1.    GO INTO NORMAL MODE SPACE.
!              --------------------------

 100  CONTINUE

      IMNV=INCINT(N,1)
      IF (IMNV.LT.IVMOD2P*NUMCP) THEN
        IKLOC=IMNV/NUMCP+1
        IK=NVMODIST(IKLOC,MYSETV)
        IM=MYMS(MOD(IMNV,NUMCP)+1)

        ICMVAL=NACM0(IM)
        ICMVAL1=(NACM0(IM)-1)/2+1

        CALL REORDAD(PVDTR(1,IKLOC,1),PVDTR(1,IKLOC,2),PVDTR(1,IKLOC,3),
     &               ZVORI,ZDIVI,ZHGTI,IM,-1)

! Progressively reduce amplitude of projections
        IF (LFLTBAL .AND.IK.LT.IVMOD2.AND.IK.GE.NVMODF1+1) THEN
          ZEPS = REAL(NVMODF2-IK)/REAL(NVMODF2-NVMODF1)
          DO JSP=1,(NCMAX+1-IM)*(MIN(1,IM)+1)
            ZVORI(JSP) = ZVORI(JSP)*ZEPS
            ZDIVI(JSP) = ZDIVI(JSP)*ZEPS
            ZHGTI(JSP) = ZHGTI(JSP)*ZEPS
          ENDDO
        ENDIF

! Project
        IIK = MIN(IK,IVMOD)
        CALL MOPRJAD(ZVORI,ZDIVI,ZHGTI,ZVORI,ZDIVI,ZHGTI,
     &               PC(ICMVAL,IIK),PB(ICMVAL),PUP,
     &               PDIAG(ICMVAL,IIK),PLOW,PFQ(ICMVAL1),
     &               PFP(ICMVAL1),KMODE,IIK,IM,KSPACE)

! Extract fields for (k,m)
        CALL REORDAD(PVDTR(1,IKLOC,1),PVDTR(1,IKLOC,2),PVDTR(1,IKLOC,3),
     &               ZVORI,ZDIVI,ZHGTI,IM,1)

        GOTO 100

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE MOPRJMAD
