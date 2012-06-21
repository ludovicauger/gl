      SUBROUTINE SIM4D(KINDIC,KDPROB,PVAZX,PZF,PVAZG,KITER)


      USE YOMDIM   , ONLY : NFLEV    ,NFLEVL   ,NFLEVG   ,NF3D     ,
     &            NFD2D    ,NSMAX    ,NSPEC2   ,NS3D     ,NUMP
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NCONF    ,NSTART   ,NSTOP    ,NCNTVAR  ,
     &            LTRAJ    ,LGUESS   ,LSIMOB   ,LELAM
      USE YOMCT3   , ONLY : NSTEP    ,NSPLI
      USE YOMCVA   , ONLY : NVADIM   ,NVA3D    ,NVA2D    ,SCALP
      USE YOMJG    , ONLY : LJGBAL   ,LJGFLT   ,LBEQLTL  ,LSTABAL
      USE YOMCOSJB , ONLY : FJBCOST
      USE YOMNMIA  , ONLY : NITNMI   ,LNMIRQ   ,LNPROJ
      USE YOMVAR   , ONLY : NITER    ,NSIMU    ,NSIM4D   ,NDIAG    ,
     &            NFRREF   ,NFRANA   ,NFRCAN   ,NFRGRA   ,NSIM4DL  ,
     &            NITER4D  ,LJC      ,LTWANA   ,LTWGRA   ,LTWINC   ,
     &            LGRASCAL
      USE YOMSP    , ONLY : SPQPRIME ,SPVOR    ,SPDIV    ,SPT      ,
     &            SPQ      ,SPW      ,SPS      ,SPSPD    ,SPSVD    ,
     &            SP5Q     ,SPSV     ,SPSP     ,SPOR
      USE YOMVRTL  , ONLY : L131TL   ,L801TL   ,LTLINT
      USE YEMSP    , ONLY : SPUB     ,SPVB
      USE YOMLAP   , ONLY : MYMS

#ifdef DOC

!**** *SIM4D*  - Controls 4-D variational job at level 2.

!     Purpose.
!     --------
!           Simulator (in minimization language). Compute the cost-function
!        and its gradient by calling the model and its adjoint.

!**   Interface.
!     ----------
!        *CALL* *SIM4D(KINDIC,KDPROB,PVAZX,PZF,PVAZG,KITER)

!        Explicit arguments :
!        --------------------
!        KINDIC : not used (for interface with M1QN3)
!        KDPROB : not used (for interface with M1QN3) except for checking
!        PVAZX  : STATE VARIABLE
!        PZF    : COST FUNCTION
!        PVAZG  : GRADIENT
!        KITER  : index of iteration given by the caller

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        SU2YOM, SUSPE0, CAINAD, SUSPEC, CAIN, CNT3, CNT3AD,
!       EVALJG, EVCOST

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        D. Vasiljevic 90-11-19
!        Bill Heckley  90-11-20 : CVAR ETC
!        F.Rabier and J.N Thepaut  91-01-15 : 4-d diagnostics
!        Bill Heckley  91-02-20 : CHOICE OF CONTROL VARIABLE
!                                             INITIALIZATION OF COST FNS
!        Bill Heckley  91-06-06 : Jg optional
!        P.C and J.N.T 91-09-24 : complete change of the design.
!        Bill Heckley  91-10-10 : efficiency of NCNTVAR=2 see also COSJG & CNT3
!        L. Labbe      93-04-15 : SIM4D used by sensitivity job
!        F. Rabier     93-12-10 : Option to read trajectory from external file
!                                 Option to write gradient w.r.t SCALP in.prod.
!        F. Rabier     94-06-24 : Option to use full traj. from external file
!                                 Option to use TL model for minimisation
!        J.N. Thepaut           : move of the filter up to sim4d.
!        F. Rabier     95-01-25 : Write-up of increments in sensitivity config.
!        Mike Fisher            : alternative Jb calculation if LBEQLTL
!        L. Isaksen             : Reordering of spectral arrays
!        M. Hamrud     95-10-01 : Interface block for SUSPEC
!        M. Hamrud     95-10-30 : New form of CLCONF
!        F. Bouttier   96-01-11 : Secure consistency between KDPROB & NVADIM
!        L. Isaksen    96-04-04 : Adapted for Message Passing
!        J. Derber     96-14-17 : alternative Jb calculation if LSTABAL
!        F. Bouttier : 96-01-11    : Secure consistency of KDPROB with NVADIM
!        F. Bouttier : 96-05-30    : Print iteration index if given
!        F. Rabier     96-09-25 : no alloc/dealloc of traj when TL option
!        E. Andersson  97-05-21 : Make iter. counter available in /common/
!        T. Bergot     98-01    : pb alloc traj if L801TL=F (suallt / suunlt)
!        L. Dragulanescu97-05-23: 3DVAR ALADIN
!     ----------------------------------------------------------------------

#endif
      IMPLICIT LOGICAL (L)

      REAL,INTENT(IN)  :: PVAZX(NVADIM)
      REAL,INTENT(OUT) :: PZF,PVAZG(NVADIM)
      INTEGER,INTENT(IN) :: KITER

!        IANATS/IGRATS : ARRAY CONTAINING ITERATIONS FOR WHICH THE
!        ANALYSIS/GRADIENT WILL BE WRITTEN TO FILE

      INTEGER IANATS(0:NSIM4DL/NFRANA),IGRATS(0:NSIM4DL/NFRGRA)
      INTEGER IREFTS(0:NSTOP/NFRREF),ICANTS(0:NSTOP/NFRCAN)

      REAL ZFJBCOSTG(NF3D+NFD2D,0:NSMAX)

      INTERFACE
#include "suspec.h"
#include "sugridf.h"
      END INTERFACE

      REAL ZSPUB(NFLEV), ZSPVB(NFLEV)

!     ------------------------------------------------------------------
      IF(NVADIM.NE.KDPROB) CALL ABOR1('SIM4D ERROR: NVADIM.NE.KDPROB')
!           Dummy use of KINDIC to avoid compiler complaints
      IINDIC=KINDIC
      NITER4D=KITER

!*       1.    Initialize
!              -----------

!*       1.1   INITIALISE ANALYSIS/GRADIENT WRITE-OUT EVENTS

      CALL MONVAR(IREFTS,ICANTS,IANATS,IGRATS)
      IF(NSIM4D.EQ.0) THEN
        WRITE(UNIT=NULOUT,FMT='('' AN WRITE-OUT EVENTS, IANATS '')')
        WRITE(UNIT=NULOUT,FMT='(40I2)') (IANATS(J),J=0,NSIMU/NFRANA)
        WRITE(UNIT=NULOUT,FMT='('' GR WRITE OUT EVENTS, IGRATS '')')
        WRITE(UNIT=NULOUT,FMT='(40I2)') (IGRATS(J),J=0,NSIMU/NFRGRA)
      ENDIF

      IREP=0
      CALL SU2YOM

!*       1.2   RE-INITIALISE COST FUNCTIONS

      IF(NCONF/100.EQ.1.OR.NCONF/100.EQ.7.OR.NCONF/100.EQ.8)THEN
        CALL SUCOS
      ENDIF

!*       1.3   RESET GRADIENT (PVAZG) TO ZERO.
!*             OR TO GRADIENT OF Jg

      IF (LBEQLTL .OR. LSTABAL) THEN
        FJBCOST(1:NS3D+NFD2D,:) = 0.
        ZFJBCOSTG(:,:) = 0.
        I=0
        DO JFIE=1,NS3D
          DO JN=0,NSMAX
            DO JM=-JN,JN
              DO JLEV=1,NFLEVG
                IF (NVA3D(JFIE,JLEV).EQ.1) THEN
                  I=I+1
!                 PVAZG(I) = 2.*RINCLJB(JFIE)*PVAZX(I)
                  PVAZG(I) = 2.*PVAZX(I)
                  ZFJBCOSTG(JFIE,ABS(JM)) = ZFJBCOSTG(JFIE,ABS(JM))
!    1                          + RINCLJB(JFIE)*PVAZX(I)*PVAZX(I)
     &                          + PVAZX(I)*PVAZX(I)
     &                          *SCALP(I)
                ENDIF
              ENDDO
            ENDDO
          ENDDO
        ENDDO

        DO JFIE=1,NFD2D
          IFIE=NS3D+JFIE
          IF(NVA2D(JFIE).EQ.1)THEN
            DO JN=0,NSMAX
              DO JM=-JN,JN
                I=I+1
!               PVAZG(I) = 2.*RINCLJB(IFIE)*PVAZX(I)
                PVAZG(I) = 2.*PVAZX(I)
                ZFJBCOSTG(IFIE,ABS(JM)) = ZFJBCOSTG(IFIE,ABS(JM))
!    1                       + RINCLJB(IFIE)*PVAZX(I)*PVAZX(I)
     &                       + PVAZX(I)*PVAZX(I)
     &                       *SCALP(I)
              ENDDO
            ENDDO
          ENDIF
        ENDDO

! Extract the part of the cost function belonging to this PE

        DO JMLOC=1,NUMP
          IM=MYMS(JMLOC)
          FJBCOST(1:NS3D+NFD2D,JMLOC)=ZFJBCOSTG(1:NS3D+NFD2D,IM)
        ENDDO
      ELSE
        IF(LELAM) THEN
          CALL SUEGTO0(NVADIM,PVAZG)
        ELSE
          CALL SUGTO0(NVADIM,PVAZG)
        ENDIF
      ENDIF

!        1.4   ALLOCATE ADDITIONAL MEMORY FOR TRAJECTORY.

       IF(NCONF.EQ.801.AND..NOT.L131TL.AND..NOT.L801TL) THEN
         CALL SUALLT
         IF(LELAM) CALL SUELLT
       ENDIF


!     ------------------------------------------------------------------

!*       2.  Fill SPA3 by the control variable and come back to physical
!            space.
!        ---------------------------------------------------------------

      LLINOR=.FALSE.
      LLSPOR=.FALSE.
      IF(NCONF/100.NE.1) THEN
        IF(LELAM) LLFIRST=.TRUE.
        CALL SUSPEC(LLFIRST,1,SPVOR,SPDIV,SPT,SPQ,SPW,SPS,SPSV,SPSP,
     &                SPOR,SPSPD,SPSVD,ZSPUB,ZSPVB,LLINOR,LLSPOR) 
        CALL CHAVAR
      ENDIF

      IF (LELAM) THEN
        DO JLEV = 1, NFLEV
          SPUB(JLEV) = ZSPUB(JLEV)
          SPVB(JLEV) = ZSPVB(JLEV)
        ENDDO
      ENDIF
!MH      IF(LREASUR) THEN
!MH        CALL SUGRIDF(1,SPOR,LLINOR,LLSPOR)
!MH      ENDIF

!*       2.3   OVERWRITE WITH ALL, OR PART, OF CONTROL VARIABLE.

      IF(LELAM) THEN
        CALL ECAIN(NVADIM,PVAZX)
      ELSE  
        CALL CAIN(NVADIM,PVAZX)
      ENDIF

!*       2.4   SAVE CONTROL VARIABLE FOR USE IN Jg COMPUTATION

      IF (LGUESS .AND. NCNTVAR.EQ.2 .AND..NOT.LBEQLTL .AND.
     &     .NOT. LSTABAL) THEN
        IF (.NOT.(LNMIRQ .OR. LNPROJ .OR. LJGBAL)) THEN
          ISTEP = NSTEP
          ISPLI = NSPLI
          NSTEP = NSTART - NITNMI
          NSPLI = 1
          CALL STEPO('T00000000')
          NSTEP = ISTEP
          NSPLI = ISPLI
        ELSE
          IF(NCONF/100.NE.8)THEN
            DO JLEV=1,NFLEVL
              DO JNM=1,NSPEC2
                SPQPRIME(JLEV,JNM)=SPQ(JLEV,JNM)
              ENDDO
            ENDDO    
          ENDIF
        ENDIF
      ENDIF

!*       2.5   CHANGE FROM CONTROL VARIABLES TO MODEL VARIABLES

      CALL CHAVARIN

!*       2.6   FILTER OF INCREMENTS.    

      IF ( (NCONF.EQ.101.OR.NCONF.EQ.131.OR.NCONF.EQ.151)
     &     .AND.LGUESS.AND.LJGBAL.AND.LJGFLT.AND..NOT.LSTABAL) THEN
        WRITE(NULOUT,*) ' HOUGH FILTER OF INCREMENTS'
        WRITE(NULOUT,*) ' X before filtering'
        IF(LELAM)THEN
          CALL ESPNORMSM(0)
!!        CALL EFLTRG
        ELSE
          CALL SPNORM(0)
          CALL FLTRG
        ENDIF
        WRITE(NULOUT,*) ' X after filtering'
        IF(LELAM)THEN
          CALL ESPNORMSM(0)
        ELSE
          CALL SPNORM(0)
        ENDIF
      ENDIF

!*       2.7   CHANGE from MODEL VARIABLES to TL MODEL VARIABLES

      IF (L131TL.OR.L801TL) THEN
        CALL SUBFGS
        IF (L801TL) THEN
          LTWINC = .TRUE. 
          NSTEP = 0
          CALL STEPO('A00000000')
          LTWINC = .FALSE. 
          IF (NSIM4D.EQ.NITER) RETURN
        ENDIF
      ENDIF
      IF (NSIM4D.EQ.0) THEN
        CALL FLUSH(NULOUT)
      ENDIF

!     ------------------------------------------------------------------

!*       3.    DIRECT INTEGRATION.
!              -------------------

      IF (L131TL.OR.L801TL) THEN
        LTLINT=.TRUE.
        IF(L131TL.OR.(L801TL.AND.NSIM4D.NE.0)) THEN
          CALL CNT3TL
        ENDIF
        LTLINT=.FALSE.
      ELSE
        IF (.NOT.LTRAJ) THEN
          CALL CNT3
        ENDIF
      ENDIF
      IF (NSIM4D.EQ.0) THEN
        CALL FLUSH(NULOUT)
      ENDIF

!     ------------------------------------------------------------------

!*       4.    ADJOINT INTEGRATION.
!              --------------------

      CALL CNT3AD
      IF (NSIM4D.EQ.0) THEN
        CALL FLUSH(NULOUT)
      ENDIF

!     ------------------------------------------------------------------

!*       5.    COME BACK TO CONTROL VARIABLE SPACE AND FILL THE GRADIENT.
!              -----------------------------------------------------------

!*       5.1  ADJOINT OF THE FILTER. 

      IF ( (NCONF.EQ.101.OR.NCONF.EQ.131.OR.NCONF.EQ.151)
     &     .AND.LGUESS.AND.LJGBAL.AND.LJGFLT.AND..NOT.LSTABAL) THEN
        WRITE(NULOUT,*) ' SIM4D: Gradient before filtering'
        IF(LELAM)THEN
          CALL ESPNORMSM(0)
        ELSE
          CALL SPNORM(0)
        ENDIF
        WRITE(NULOUT,*) ' HOUGH FILTER OF INCREMENTS - ADJOINT'
        IF (LELAM) THEN
!!         CALL EFLTRGAD
        ELSE
         CALL FLTRGAD
        ENDIF
        WRITE(NULOUT,*) ' SIM4D: Gradient after filtering'
        IF(LELAM)THEN
          CALL ESPNORMSM(0)
        ELSE
          CALL SPNORM(0)
        ENDIF
      ENDIF

!*       5.2   COME BACK TO CONTROL VARIABLE SPACE

      CALL CHAVARINAD

!*       5.3  RETRIEVE STORED GRADIENT OF Jg AND COMBINE WITH OTHER TERMS

      IF (LGUESS .AND. NCNTVAR.EQ.2 .AND..NOT.LBEQLTL .AND. .NOT.
     &     LSTABAL) THEN
        IF (.NOT.(LNMIRQ.OR.LNPROJ.OR.LJGBAL)) THEN
          IF (LJC) THEN
            ISTEP = NSTEP
            ISPLI = NSPLI
            NSTEP = NSTART - NITNMI
            NSPLI = 1
            CALL STEPO('B00000000')
            NSTEP = ISTEP
            NSPLI = ISPLI
          ENDIF
          CALL ADD5TO3
        ELSE
          IF (LNMIRQ .OR. LJC) THEN
            DO JLEV=1,NFLEVL
              DO JNM=1,NSPEC2
                SP5Q(JLEV,JNM)=SPQPRIME(JLEV,JNM)
              ENDDO
            ENDDO    
          ENDIF
          CALL ADD5TO3Q
        ENDIF
      ENDIF

!*       5.4   STORE THE FINAL GRADIENT

      IF(LELAM) THEN
        CALL ECAINAD(NVADIM,PVAZG)
      ELSE
        CALL CAINAD(NVADIM,PVAZG)
      ENDIF

!     ------------------------------------------------------------------

!*       6.    SUM UP COST FUNCTION, RELEASE SPACE FOR TRAJECTORY.
!              ---------------------------------------------------

      IF(NCONF.EQ.801.AND..NOT.L131TL.AND..NOT.L801TL) THEN
        CALL SUUNLT
      ENDIF

      CALL EVCOST(PZF)
      CALL SCAAS(NVADIM,PVAZG,PVAZG,ZPSC)
      WRITE(NULOUT,'('' GREPGRAD - ITER,SIM,GRAD,J   '',
     &              2(1X,I3),2(1X,E22.16))')  NITER4D,NSIM4D,ZPSC,PZF
      IF(NITER4D.LE.5) THEN
        WRITE(NULOUT,'('' GREPGRAD_hex - ITER,SIM,GRAD,J   '',
     &   2(1X,I3),2(1X,Z17))') NITER4D,NSIM4D,ZPSC,PZF
      ENDIF 
!     ------------------------------------------------------------------

!*       7.    DIAGNOSTIC WRITE OUT OF GRADIENT
!              --------------------------------

      IF(NCONF/100.EQ.1.OR.NCONF/100.EQ.8) THEN
        IF(IGRATS(NSIM4D/NFRGRA).EQ.1.AND.MOD(NSIM4D,NFRGRA).EQ.0
     &     .OR. NSIM4D.EQ.NSIM4DL) THEN

          IF (LGRASCAL) THEN
!           WRITE GRADIENT WITH RESPECT TO SCALP INNER-PRODUCT
            IF(LELAM) THEN
              CALL ECAIN(NVADIM,ZVANA)
            ELSE
              CALL CAIN(NVADIM,ZVANA)
            ENDIF
            LTWGRA=.TRUE.

            CALL STEPO('A00000000')
            LTWGRA=.FALSE.
          ENDIF
        ENDIF
      ENDIF
!     ------------------------------------------------------------------

!*       8.    WRITE ANALYSIS
!              --------------

      IF (NCONF/100.EQ.1.AND.LSIMOB) THEN
        IF(IANATS(NSIM4D/NFRANA).EQ.1.AND.MOD(NSIM4D,NFRANA).EQ.0
     &     .OR. NSIM4D.EQ.NSIM4DL) THEN
          IF(LELAM) THEN
            CALL ECAIN(NVADIM,PVAZX)
          ELSE
            CALL CAIN(NVADIM,PVAZX)
          ENDIF
          LTWANA=.TRUE.
          CALL STEPO('A00000000')
          IF(LELAM)THEN
            CALL ESPNORMSM(0)
          ELSE
            CALL SPNORM(0)
          ENDIF
          LTWANA=.FALSE.
        ENDIF
      ENDIF

!*       8.2   INCREASE SIMULATION COUNTER

      ICONF=NCONF/100
      IF((ICONF.EQ.1.OR.ICONF.EQ.8).AND.NDIAG.NE.0
     &     .AND.NSIM4D.NE.NSIM4DL) THEN
        NSIM4D=NSIM4D+1
      ENDIF
      IF (NSIM4D.LE.2) THEN
        CALL FLUSH(NULOUT)
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SIM4D
