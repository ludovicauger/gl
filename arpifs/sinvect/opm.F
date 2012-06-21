      SUBROUTINE OPM(KDIM,PX,PY)

!**** *OPM*  - Matrix M in Lanczos code (A*x=l*M*x)


!     Purpose.
!     --------
!           For input PX gives the output PY=M*PX

!**   Interface.
!     ----------
!        *CALL* *OPM(KDIM,PX,PY)

!        Explicit arguments :
!        --------------------
!        KDIM : dimension of the problem
!        PX   : input vector (do NOT modify inside the subroutine)
!        PY   : output vector

!     Implicit arguments : none
!     --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     SPTRLCZTL,SPTRLCZAD,SIM4D,SUSCAL,   

!     Reference.
!     ----------
!        Lanczos code

!     Author.
!     -------
!        Roberto Buizza  *ECMWF*

!     Modifications.
!     --------------
!        Original :       92-02-25
!        Jan Barkmeijer : 96-10-21 option to evaluate the Hessian
!        M.Hamrud       : 98-01-10 Extend use of parallel vectors
 !     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : NCONF    ,NSTOP    ,LSIMOB
      USE YOMLUN   , ONLY : NULOUT
      USE YOMSP    , ONLY : SPQ
      USE YOMCVA   , ONLY : NVADIM   ,VAZG     ,SCALPSQRT,SCALPSQRT_DV
      USE YOMVAR   , ONLY : NSIM4D
      USE YOMLCZ   , ONLY : NLANTYPE ,NWTRMIN0 ,NWTRMAX0 ,COEQTERM ,
     &            LSPTRLC0
      USE YOMJG    , ONLY : LSUBFG
      USE YOMCAIN  , ONLY : CAIN     ,CAININ
      USE YOM_DISTRIBUTED_VECTORS

      IMPLICIT LOGICAL (L)

      TYPE(DISTRIBUTED_VECTOR),INTENT(IN)  :: PX
      TYPE(DISTRIBUTED_VECTOR),INTENT(OUT) :: PY

      REAL ZVAZX(KDIM),ZF,ZVAZG(KDIM)
      INTEGER ISTOPJ 
      TYPE(DISTRIBUTED_VECTOR) :: ZVAZY,ZVAZH
!     ------------------------------------------------------------------

!*    1. Compute y=Mx for Lanczos algorithm
!     -------------------------------------

!---------------------------------------------------------
      WRITE(NULOUT,*) 'SUBROUTINE OPM'
      ISTOPJ=NSTOP
      NSTOP=0
      CALL ALLOCATE_VECTOR(ZVAZY,KDIM)
      CALL ALLOCATE_VECTOR(ZVAZH,KDIM)
      ISTART=ZVAZY%LOCAL_START
      IEND=ZVAZY%LOCAL_END
!---------------------------------------------------------   
   
      PY%local(:)=PX%local(:)

!     -------------------------------------------------------------------

      IF((NLANTYPE.EQ.6).OR.(NLANTYPE.EQ.8)) THEN

!     - spectral truncation


!*  copy of the input vector

        ZVAZY%local(:)=PX%local(:)

        IF (LSPTRLC0) THEN
          ZVAZX(:)=ZVAZY
          CALL SPTRLCZTL(ZVAZX,ZVAZG,NWTRMIN0,NWTRMAX0)
          ZVAZY=ZVAZG(:)
        ENDIF

! setting q to zero

        IF (COEQTERM.EQ. 0.0) THEN
          CALL CAIN (ZVAZY)
          SPQ(:,:)=0.0
          CALL CAININ (ZVAZY)
        ENDIF 

! nconf=131 is essential

        NCONF=131
        CALL SUSCAL

        LSIMOB=.FALSE.
        LSUBFG=.TRUE.

        WHERE(SCALPSQRT_DV%LOCAL(:).NE.0)
          ZVAZY%local(:)=ZVAZY%local(ISTART:IEND)/SCALPSQRT_DV%local(:)
        ELSEWHERE
          ZVAZY%local(:)=0.0
        ENDWHERE

!* compute the second gradient ZVAZH needed for the Hessian

        CALL SIM4D(4,KDIM,ZVAZY,ZF,ZVAZH,NSIM4D)

! VAZG is the gradient at xb

        
        ZVAZH%LOCAL(:)=ZVAZH%LOCAL(:)-VAZG%LOCAL(:)

        PY%local(:)=0.5*ZVAZH%local(:)*SCALPSQRT_DV%local(:)

        IF (COEQTERM.EQ. 0.0) THEN
          CALL CAIN (PY)
          SPQ(:,:)=0.0
          CALL CAININ (PY)
        ENDIF

        IF(LSPTRLC0) THEN
          ZVAZG(:)=PY
          CALL SPTRLCZAD(ZVAZG,ZVAZX,NWTRMIN0,NWTRMAX0)
          PY=ZVAZX(:)
        ENDIF

      ENDIF

!-------------------------------------
! return namelist value to nstop    
      NSTOP=ISTOPJ
!-------------------------------------
! problems with high values of nsim4d
! QC (LVARQCG) starts with nsim4d=30

      NSIM4D=20
      CALL DEALLOCATE_VECTOR(ZVAZY)
      CALL DEALLOCATE_VECTOR(ZVAZH)
      
!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE OPM
!     ------------------------------------------------------------------
