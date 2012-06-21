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
!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : NCONF    ,NSTOP    ,LSIMOB
      USE YOMLUN   , ONLY : NULOUT
      USE YOMSP    , ONLY : SPQ
      USE YOMCVA   , ONLY : NVADIM   ,VAZG     ,SCALP
      USE YOMVAR   , ONLY : NSIM4D
      USE YOMLCZ   , ONLY : NLANTYPE ,NWTRMIN0 ,NWTRMAX0 ,COEQTERM ,
     &            LSPTRLC0
      USE YOMJG    , ONLY : LSUBFG

      IMPLICIT LOGICAL (L)

      REAL PX(KDIM),PY(KDIM),ZVAZX(KDIM),ZVAZH(KDIM),
     &     ZF,ZVAZG(KDIM),ZVAZY(KDIM),ZPXC(KDIM)
      INTEGER ISTOPJ 
!     ------------------------------------------------------------------

!*    1. Compute y=Mx for Lanczos algorithm
!     -------------------------------------

!---------------------------------------------------------
      WRITE(NULOUT,*) 'SUBROUTINE OPM'
      ISTOPJ=NSTOP
      NSTOP=0
!---------------------------------------------------------      
      DO J=1,KDIM
        PY(J)=PX(J)
      ENDDO

!     -------------------------------------------------------------------

      IF(NLANTYPE.EQ.6) THEN

!     - spectral truncation

        IF (LSPTRLC0) THEN
          DO J=1,KDIM
            ZPXC(J)=PX(J)
          ENDDO
          CALL SPTRLCZTL(ZPXC,PX,NWTRMIN0,NWTRMAX0)
        ENDIF

! setting q to zero

        IF (COEQTERM.EQ. 0.0) THEN
          CALL CAIN(NVADIM,PX)
          SPQ(:,:)=0.0
          CALL CAININ(NVADIM,PX)
        ENDIF 

! nconf=131 is essential

        NCONF=131
        CALL SUSCAL

        LSIMOB=.FALSE.
        LSUBFG=.TRUE.

!*  copy of the input vector

        DO J=1,KDIM
          ZPXC(J)=PX(J)
        ENDDO

        DO JN=1,KDIM
          IF(SCALP(JN).EQ.0) THEN
            Z=0.0
          ELSE
            Z=SQRT(ABS( 1./SCALP(JN) ))
          ENDIF
          ZVAZY(JN)=ZPXC(JN)*Z
        ENDDO

!* compute the second gradient ZVAZH needed for the Hessian

        CALL SIM4D(4,KDIM,ZVAZY,ZF,ZVAZH,NSIM4D)

! VAZG is the gradient at xb

        DO J=1,KDIM
          ZVAZG(J)=ZVAZH(J)-VAZG(J)
        ENDDO

        DO J=1,KDIM
          PY(J)=0.5*ZVAZG(J)*SQRT(SCALP(J))
        ENDDO

        IF (COEQTERM.EQ. 0.0) THEN
          CALL CAIN(NVADIM,PY)
          SPQ(:,:)=0.0
          CALL CAININ(NVADIM,PY)
        ENDIF

        IF(LSPTRLC0) THEN
          DO J=1,KDIM
            ZPXC(J)=PY(J)
          ENDDO
          CALL SPTRLCZAD(ZPXC,PY,NWTRMIN0,NWTRMAX0)
        ENDIF

      ENDIF

!-------------------------------------
! return namelist value to nstop    
      NSTOP=ISTOPJ
!-------------------------------------
! problems with high values of nsim4d
! QC (LVARQCG) starts with nsim4d=30

      NSIM4D=20
      
!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE OPM
!     ------------------------------------------------------------------

