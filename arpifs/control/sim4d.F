      SUBROUTINE SIM4D(KINDIC,KDPROB,PVAZX,PZF,PVAZG,KITER)


      USE YOMDIM   , ONLY : NFLEV    ,NFLEVL   ,NFLEVG   ,NF3D     ,
     &            NFD2D    ,NSMAX    ,NSPEC2   ,NS3D     ,NUMP
      USE YOMLUN   , ONLY : NULOUT   ,NULERR
      USE YOMCT0   , ONLY : NCONF    ,NSTART   ,NSTOP    ,NCNTVAR  ,
     &            LTRAJ    ,LGUESS   ,LSIMOB   ,LELAM
      USE YOMCT3   , ONLY : NSTEP    ,NSPLI
      USE YOMCVA   , ONLY : NVADIM   ,NVA3D    ,NVA2D    ,SCALP_DV ,
     &            NVAFRE   ,NVATOVV
      USE YOMJG    , ONLY : LJGBAL   ,LJGFLT   ,LBEQLTL  ,LSTABAL
      USE YOMCOSJB , ONLY : FJBCOST  ,RINCLJB
      USE YOMNMIA  , ONLY : NITNMI   ,LNMIRQ   ,LNPROJ
      USE YOMVAR   , ONLY : NITER    ,NSIMU    ,NSIM4D   ,NDIAG    ,
     &            NFRREF   ,NFRANA   ,NFRCAN   ,NFRGRA   ,NSIM4DL  ,
     &            NITER4D  ,LJC      ,LTWANA   ,LTWGRA   ,LTWINC   ,
     &            LGRASCAL ,LTOVSCV
      USE YOMSP    , ONLY : SPQPRIME ,SPVOR    ,SPDIV    ,SPT      ,
     &            SPQ      ,SPO3     ,SPW      ,SPS      ,SPSPD    ,
     &            SPSVD    ,SPSV     ,SPSP     ,SPOR     ,SP5Q     
      USE YOMVRTL  , ONLY : L131TL   ,L801TL   ,LTLINT
      USE YEMSP    , ONLY : SPUB     ,SPVB
      USE YOMLAP   , ONLY : MYMS
      USE YEMLAP   , ONLY : NCPL4N
      USE YOMTNEWT , ONLY : LSIMPLE  ,GFULL    ,GFIRST   ,XFIRST
      USE YOMDIMO  , ONLY : NOBTOVG
      USE YOM_DISTRIBUTED_VECTORS
      USE SUB_SCAAS

#ifdef DOC

!**** *SIM4D*  - Controls 4-D variational job at level 2.

!     Purpose.
!     --------
!           Simulator (in minimization language). Compute the cost-function
!        and its gradient by calling the model and its adjoint.

!     Interface.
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
!        F. Bouttier   97-10-20 & M. Hamrud : Speed up Jb in cont.var space
!        F. Bouttier   97-08-05 : add printouts and scrap RINCLJB
!        E. Holm       97-12-01 : Ozone included
!        F. Rabier     98-01-07 : add PPFLUSH  and bugfix in LGRASCAL
!        M.Hamrud    : 98-01-10 : Minimisation parallelized
!        T. Bergot     98-01    : pb alloc traj if L801TL=F (suallt / suunlt)
!        L. Dragulanescu97-05-23: 3DVAR ALADIN
!        C. Fischer& C. Soci 98-03-25: modify call to ecain/cain in section 7
!        R. El Khatib  98-04-02 : Cleanup 3DVAR ALADIN
!        E. Andersson  98-08-18 : TOVS control variable
!        C. Fischer& M. Siroka 98-12-16: aladin weights for metric term
!     ----------------------------------------------------------------------

#endif
      USE YOMCAIN , ONLY : CAIN, CAINAD
      USE YEMECAIN, ONLY : ECAIN, ECAINAD
      IMPLICIT LOGICAL (L)

      TYPE (DISTRIBUTED_VECTOR),INTENT(INOUT)  :: PVAZX
      TYPE (DISTRIBUTED_VECTOR),INTENT(OUT)    :: PVAZG
      REAL,INTENT(OUT) :: PZF
      INTEGER,INTENT(IN) :: KITER

!        IANATS/IGRATS : ARRAY CONTAINING ITERATIONS FOR WHICH THE
!        ANALYSIS/GRADIENT WILL BE WRITTEN TO FILE

      INTEGER IANATS(0:NSIM4DL/NFRANA),IGRATS(0:NSIM4DL/NFRGRA)
      INTEGER IREFTS(0:NSTOP/NFRREF),ICANTS(0:NSTOP/NFRCAN)

      REAL ZFJBCOSTG(NF3D+NFD2D+NVATOVV,0:NSMAX)
      REAL ZMETRIC(NVAFRE)
      REAL,ALLOCATABLE :: ZVAZX(:),ZVAZG(:)
      TYPE (DISTRIBUTED_VECTOR) :: ZWORK1_DV, ZWORK2_DV

      INTERFACE
#include "suspec.h"
#include "sugridf.h"
      END INTERFACE

!     ------------------------------------------------------------------
      IF(NVADIM.NE.KDPROB) CALL ABOR1('SIM4D ERROR: NVADIM.NE.KDPROB')
      CALL GSTATS(21,0)
!           Dummy use of KINDIC to avoid compiler complaints
      IINDIC=KINDIC
      IF (.NOT.LSIMPLE) NITER4D=KITER

!        1.    Initialize
!              -----------

!        1.1   INITIALISE ANALYSIS/GRADIENT WRITE-OUT EVENTS

      WRITE(NULOUT,*) '-------Simulator : initializations ---------',
     &                '-------------------------------'
      CALL MONVAR(IREFTS,ICANTS,IANATS,IGRATS)
      IF(NSIM4D.EQ.0) THEN
        WRITE(UNIT=NULOUT,FMT='('' AN WRITE-OUT EVENTS, IANATS '')')
        WRITE(UNIT=NULOUT,FMT='(40I2)') (IANATS(J),J=0,NSIMU/NFRANA)
        WRITE(UNIT=NULOUT,FMT='('' GR WRITE OUT EVENTS, IGRATS '')')
        WRITE(UNIT=NULOUT,FMT='(40I2)') (IGRATS(J),J=0,NSIMU/NFRGRA)
      ENDIF

      IREP=0
      CALL SU2YOM

!        1.2   RE-INITIALISE COST FUNCTIONS

      IF(NCONF/100.EQ.1.OR.NCONF/100.EQ.7.OR.NCONF/100.EQ.8)THEN
        CALL SUCOS
      ENDIF

!        1.3   RESET GRADIENT (PVAZG) TO ZERO.
!*             OR TO GRADIENT OF Jb

      IF (LBEQLTL .OR. LSTABAL) THEN
!       Warning - here Jb is not stratified according to m
        WRITE(NULOUT,*) '-------Simulator : cost-function Jb --------',
     &                '-------------------------------'
        FJBCOST(1:NF3D+NFD2D+NVATOVV,:) = 0.
        ZFJBCOSTG(:,:) = 0.
        ALLOCATE(ZVAZX(KDPROB))
        ALLOCATE(ZVAZG(KDPROB))
        ZVAZG(PVAZG%LOCAL_START:PVAZG%LOCAL_END)=0.0
        ZVAZX(:)=PVAZX

!     Define Spectral Metric
        III=0
        IF (LELAM) THEN
          ZMETRIC(:)=1.
        ELSE
          DO JN=0,NSMAX
            DO JM=-JN,JN
              III=III+1
              ZMETRIC(III)=1.+MIN(1.,ABS(REAL(JM)))
            ENDDO
          ENDDO
        ENDIF

!     Jb for 3D-fields
        IOFF=0
        DO JFIE=1,NF3D
          IF (NVA3D(JFIE)==1) THEN
            IST  = IOFF
            IOFF = IOFF+NFLEVG*NVAFRE
            DO JLEV=1,NFLEVG
              IST = IST+1
              DO JNM=1,NVAFRE
               I = IST+(JNM-1)*NFLEVG
               ZVAZG(I) = 2.*ZVAZX(I)
               ZFJBCOSTG(JFIE,1)=ZFJBCOSTG(JFIE,1)
     &                         +ZVAZX(I)*ZVAZX(I)*ZMETRIC(JNM)
              ENDDO
            ENDDO
          ENDIF
        ENDDO

!     Jb for 2D-fields
        I=IOFF
        DO JFIE=1,NFD2D
          IFIE=NF3D+JFIE
          IF (NVA2D(JFIE)==1) THEN
            DO JJ=1,NVAFRE
              I=I+1
              ZVAZG(I) = 2.*ZVAZX(I)
              ZFJBCOSTG(IFIE,1)=ZFJBCOSTG(IFIE,1)
     &                        +ZVAZX(I)*ZVAZX(I)*ZMETRIC(JJ)
            ENDDO
          ENDIF
        ENDDO

!     Jb for TOVS control variable
        IF(LTOVSCV) THEN
          DO JFIE=1,NVATOVV
            IFIE=NF3D+NFD2D+JFIE
            DO J=1,NOBTOVG
              I=I+1
              ZVAZG(I) = 2.*ZVAZX(I)
              ZFJBCOSTG(IFIE,1)=ZFJBCOSTG(IFIE,1)
     &                          +ZVAZX(I)*ZVAZX(I)
            ENDDO
          ENDDO
        ENDIF
            
        IF(I.NE.NVADIM)THEN
          WRITE(NULERR,FMT='('' ERROR SIM4D '',2I6)')I,NVADIM
          CALL ABOR1('SIM4D: I NE NVADIM in 1.3')
        ENDIF

! Extract the part of the cost function belonging to this PE

        DO JMLOC=1,NUMP
          IM=MYMS(JMLOC)
          FJBCOST(1:IFIE,JMLOC)=ZFJBCOSTG(1:IFIE,IM)
        ENDDO
        PVAZG%LOCAL(:)=ZVAZG(PVAZG%LOCAL_START:PVAZG%LOCAL_END)
        DEALLOCATE(ZVAZX)
        DEALLOCATE(ZVAZG)
      ELSE
        PVAZG%LOCAL(:)=0.0
      ENDIF

!        1.4   ALLOCATE ADDITIONAL MEMORY FOR TRAJECTORY.

       IF(NCONF.EQ.801.AND..NOT.L131TL.AND..NOT.L801TL) THEN
         CALL SUALLT
         IF(LELAM) CALL SUELLT
       ENDIF
!     ------------------------------------------------------------------

!        2.  Fill SPA3 by the control variable and come back to physical
!            space.
!        ---------------------------------------------------------------

      LLINOR=.FALSE.
      LLFIRST=.TRUE.
      IF(NCONF/100.NE.1) THEN
        CALL SUSPEC(LLFIRST,1,SPVOR,SPDIV,SPT,SPQ,SPO3,SPW,SPS,SPSPD,
     &              SPSVD,SPSV,SPSP,SPOR,SPUB,SPVB,LLINOR,LLSPOR) 
        CALL CHAVAR
      ENDIF


!        2.3   OVERWRITE WITH ALL, OR PART, OF CONTROL VARIABLE.

      IF(LELAM) THEN
        CALL ECAIN(PVAZX)
      ELSE  
        CALL CAIN (PVAZX)
      ENDIF

!        2.4   SAVE CONTROL VARIABLE FOR USE IN Jg COMPUTATION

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

!        2.5   CHANGE FROM CONTROL VARIABLES TO MODEL VARIABLES

      WRITE(NULOUT,*) '-------Simulator : convert state from control ',
     &                'to physical space -----------'
      CALL CHAVARIN

!        2.6   FILTER OF INCREMENTS.    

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

!        2.7   CHANGE FROM MODEL VARIABLES to TL MODEL VARIABLES

      IF (L131TL.OR.L801TL) THEN
        WRITE(NULOUT,*) '-------Simulator : change from model to TL ',
     &                ' variables -------------------'
        CALL SUBFGS
        IF (L801TL) THEN
          LTWINC = .TRUE. 
          NSTEP = 0
          CALL STEPO('A00000000')
          CALL PPFLUSH
          CALL PPCLOSE
          LTWINC = .FALSE. 
          IF (NSIM4D.EQ.NITER) RETURN
        ENDIF
      ENDIF
      IF (NSIM4D==0) CALL FLUSH(NULOUT)

!     ------------------------------------------------------------------

!        3.    DIRECT INTEGRATION.
!              -------------------

      WRITE(NULOUT,*) '-------Simulator : call direct and adjoint ',
     &                ' model -----------------------'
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
      IF (NSIM4D==0) CALL FLUSH(NULOUT)

!     ------------------------------------------------------------------

!        4.    ADJOINT INTEGRATION.
!              --------------------

      CALL CNT3AD
      IF (NSIM4D==0) CALL FLUSH(NULOUT)

!     ------------------------------------------------------------------

!        5.    COME BACK TO CONTROL VARIABLE SPACE AND FILL THE GRADIENT.
!              -----------------------------------------------------------

!        5.1  ADJOINT OF THE FILTER. 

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

!        5.2   COME BACK TO CONTROL VARIABLE SPACE

      CALL CHAVARINAD

!        5.3  RETRIEVE STORED GRADIENT OF Jg AND COMBINE WITH OTHER TERMS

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

!        5.4   STORE THE FINAL GRADIENT

      IF(LELAM) THEN
        CALL ECAINAD(PVAZG)
      ELSE
        CALL CAINAD (PVAZG)
      ENDIF
!
!     ------------------------------------------------------------------

!*       6.    SUM UP COST FUNCTION, RELEASE SPACE FOR TRAJECTORY.
!              ---------------------------------------------------

      IF(NCONF.EQ.801.AND..NOT.L131TL.AND..NOT.L801TL) THEN
        CALL SUUNLT
      ENDIF
      
      CALL GSTATS(48,0)
      CALL EVCOST(PZF)
      CALL SCAAS(NVADIM,PVAZG,PVAZG,ZPSC)
      CALL GSTATS(48,1)
      WRITE(NULOUT,'('' GREPGRAD - LSIMPLE,ITER,SIM,GRAD,J   '',
     &              L1,2(1X,I3),2(1X,E22.16))')
     &              LSIMPLE,NITER4D,NSIM4D,ZPSC,PZF
      IF(NITER4D.LE.5) THEN
        WRITE(NULOUT,'('' GREPGRAD_hex - LSIMPLE,ITER,SIM,GRAD,J   '',
     &                L1,2(1X,I3),2(1X,Z17))')
     &                LSIMPLE,NITER4D,NSIM4D,ZPSC,PZF
      ENDIF
!     ------------------------------------------------------------------

!        7.    DIAGNOSTIC WRITE OUT OF GRADIENT
!              --------------------------------

      IF(NCONF/100.EQ.1.OR.NCONF/100.EQ.8) THEN
        IF(IGRATS(NSIM4D/NFRGRA).EQ.1.AND.MOD(NSIM4D,NFRGRA).EQ.0
     &     .OR. NSIM4D.EQ.NSIM4DL) THEN

          IF (LGRASCAL) THEN
!           WRITE GRADIENT WITH RESPECT TO SCALP INNER-PRODUCT
            IF(LELAM) THEN
              CALL ECAIN(PVAZG)
            ELSE
              CALL CAIN(PVAZG)
            ENDIF
            LTWGRA=.TRUE.

            CALL STEPO('A00000000')
            LTWGRA=.FALSE.
          ENDIF
        ENDIF
      ENDIF
!     ------------------------------------------------------------------

!        8.    WRITE ANALYSIS
!              --------------

      IF (NCONF/100.EQ.1.AND.LSIMOB) THEN
        IF(IANATS(NSIM4D/NFRANA).EQ.1.AND.MOD(NSIM4D,NFRANA).EQ.0
     &     .OR. NSIM4D.EQ.NSIM4DL) THEN
          WRITE(NULOUT,*) '-------Simulator : write analysis ---------',
     &                ' -----------------------------'
          IF(LELAM) THEN
            CALL ECAIN(PVAZX)
          ELSE
            CALL CAIN(PVAZX)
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

!        8.2   INCREASE SIMULATION COUNTER

      ICONF=NCONF/100
      IF((ICONF.EQ.1.OR.ICONF.EQ.8).AND.NDIAG.NE.0
     &     .AND.NSIM4D.NE.NSIM4DL) THEN
        NSIM4D=NSIM4D+1
      ENDIF
      IF (NSIM4D<=2) CALL FLUSH(NULOUT)

!        8.3   Modify the gradient if in the inner iterations of tnewt

      IF (LSIMPLE) THEN
        CALL ALLOCATE_VECTOR (ZWORK1_DV,NVADIM)
        CALL ALLOCATE_VECTOR (ZWORK2_DV,NVADIM)

        ZWORK1_DV%local(:) = GFULL%local(:)-GFIRST%local(:)
        ZWORK2_DV%local(:) = PVAZX%local(:)-XFIRST%local(:)

        CALL SCAAS(NVADIM,ZWORK1_DV,ZWORK2_DV,ZPSC)
        PZF = PZF + ZPSC

        CALL DEALLOCATE_VECTOR (ZWORK1_DV)
        CALL DEALLOCATE_VECTOR (ZWORK2_DV)

        WHERE (SCALP_DV%local(:) .NE. 0.)
          PVAZG%local(:)= PVAZG%local(:) +GFULL%local(:)-GFIRST%local(:)
        ENDWHERE
      ENDIF

      CALL GSTATS(21,1)
!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SIM4D
