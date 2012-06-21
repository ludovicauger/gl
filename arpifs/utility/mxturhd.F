      SUBROUTINE MXTURHD(KLX,KVX,KVXS,KT,LDMT,PA,PB,PC,PY,PX)

#ifdef DOC

!**** *MXTURE*   - Resolution of a set of triangular tridiagonal systems.

!     Purpose.    Resolution of a set of triangular tridiagonal systems.
!     --------

!    Example, for KLX=4:

!    PY is known, PX is unknown. We want to find PX, solution of the
!     following system, for l=1 to KVX, i=1 to KIX.

!    * KT = -2:

!    I PA(l,1)    0       0       0    I   I PX(l,1,i) I   I PY(l,1,i) I
!    I PB(l,1) PA(l,2)    0       0    I   I PX(l,2,i) I   I PY(l,2,i) I
!    I PC(l,1) PB(l,2) PA(l,3)    0    I * I PX(l,3,i) I = I PY(l,3,i) I
!    I    0    PC(l,2) PB(l,3) PA(l,4) I   I PX(l,4,i) I   I PY(l,4,i) I

!    * KT = -3:

!    I    1       0       0       0    I   I PX(l,1,i) I   I PY(l,1,i) I
!    I PB(l,1)    1       0       0    I   I PX(l,2,i) I   I PY(l,2,i) I
!    I PC(l,1) PB(l,2)    1       0    I * I PX(l,3,i) I = I PY(l,3,i) I
!    I    0    PC(l,2) PB(l,3)    1    I   I PX(l,4,i) I   I PY(l,4,i) I

!    Dummy array PA is not used in this case.

!    * KT = 1:

!    I    1    ZB(l,1) ZC(l,1)    0    I   I PX(l,1,i) I   I PY(l,1,i) I
!    I    0       1    ZB(l,2) ZC(l,2) I   I PX(l,2,i) I   I PY(l,2,i) I
!    I    0       0       1    ZB(l,3) I * I PX(l,3,i) I = I PY(l,3,i) I
!    I    0       0       0       1    I   I PX(l,4,i) I   I PY(l,4,i) I

!    where ZB(l,j)=PB(l,j)/PA(l,j); ZC(l,j)=PC(l,j)/PA(l,j) .

!    * KT = 2:

!    I PA(l,1) PB(l,1) PC(l,1)    0    I   I PX(l,1,i) I   I PY(l,1,i) I
!    I    0    PA(l,2) PB(l,2) PC(l,2) I   I PX(l,2,i) I   I PY(l,2,i) I
!    I    0       0    PA(l,3) PB(l,3) I * I PX(l,3,i) I = I PY(l,3,i) I
!    I    0       0       0    PA(l,4) I   I PX(l,4,i) I   I PY(l,4,i) I

!    * KT = 3:

!    I    1    PB(l,1) PC(l,1)    0    I   I PX(l,1,i) I   I PY(l,1,i) I
!    I    0       1    PB(l,2) PC(l,2) I   I PX(l,2,i) I   I PY(l,2,i) I
!    I    0       0       1    PB(l,3) I * I PX(l,3,i) I = I PY(l,3,i) I
!    I    0       0       0       1    I   I PX(l,4,i) I   I PY(l,4,i) I

!    Dummy array PA is not used in this case.

!**   Interface.
!     ----------
!        *CALL* *MXTURHD(KLX,KVX,KVXS,KT,LDMT,PA,PB,PC,PY,PX)

!        Explicit arguments :
!        --------------------
!         KLX:        - Dimension of the system.                    (input)
!         KVX:        - Number of variables (based on  NFLEVL )     (input)
!         KVXS:       - Surdimension based on NFLEVG for PA,PB,PC   (input)
!         KT:         - Type of matrix (see figures above).         (input)
!                       Only values -2 , 1 and 3 are considered
!         LDMT:       - .T.: copy of PX on PY at the end of subr.   (input)
!                       .F.: no copy.
!         PA,PB,PC:   - non-zero diagonals of the triangular        (input)
!                       matrixes (see figures above).
!                       Caution! All PA coefficients must be non 0.
!                       Initialisation in SUHDU (based on NFLEVG)
!         PY:         - known vector.                               (input)
!         PX:         - unknown vector.                             (output)

!        Implicit arguments :
!        --------------------
!        none.

!     Method.
!     -------
!        See documentation

!        Restriction of MXTURE for cases KT =-2 , 1 or 3, and 2D dimensionning of
!        PX and PY

!     Externals.
!     ----------
!        None.
!        Called by SPCHOR ONLY !

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        (MXTURE) K. YESSAD: OCTOBER 1993.
!        MXTURHD : Jean Latour (CRI) September 1996

!     Modifications.
!     --------------
!     L.Isaksen 96-12-12 : More MXTURE options added, cleaned

!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

!     INPUT:
      REAL,INTENT(IN)    :: PA(KVX,KLX), PB(KVX,KLX), PC(KVX,KLX)
      REAL,INTENT(INOUT) :: PY(KVXS,KLX)
      REAL,INTENT(OUT)   :: PX(KVXS,KLX)

! If LDMT=.F. PY is an input array only, otherwise it is updated at the end

!      ----------------------------------------------------------------

!*       1.    COMPUTATION OF PX.
!              ------------------

      IF (KT.EQ.-3) THEN

        PX(:,1)=PY(:,1)

        IF (KLX.GE.2) THEN
          DO JV=1,KVX
            ZBB=PB(JV,1)
            PX(JV,2)=PY(JV,2)-ZBB*PX(JV,1)
          ENDDO
        ENDIF

        IF (KLX.GE.3) THEN
          DO JL=3,KLX
            DO JV=1,KVX
              ZBB=PB(JV,JL-1)
              ZCC=PC(JV,JL-2)
              PX(JV,JL)=PY(JV,JL)-ZBB*PX(JV,JL-1)-ZCC*PX(JV,JL-2)
            ENDDO
          ENDDO
        ENDIF

      ELSEIF (KT.EQ.-2) THEN

        DO JV=1,KVX
          PX(JV,1)=PY(JV,1)/PA(JV,1)
        ENDDO

        IF (KLX.GE.2) THEN
          DO JV=1,KVX
            PX(JV,2)=(PY(JV,2)-PB(JV,1)*PX(JV,1))/PA(JV,2)
          ENDDO
        ENDIF

        IF (KLX.GE.3) THEN
          DO JL=3,KLX
            DO JV=1,KVX
              PX(JV,JL)=(PY(JV,JL)-PC(JV,JL-2)*PX(JV,JL-2)
     &                 -PB(JV,JL-1)*PX(JV,JL-1))/PA(JV,JL)
            ENDDO
          ENDDO
        ENDIF

      ELSEIF (KT.EQ.1) THEN

        PX(:,KLX)=PY(:,KLX)

        IF (KLX.GE.2) THEN
          DO JV=1,KVX
            ZBB=PB(JV,KLX-1)/PA(JV,KLX-1)
            PX(JV,KLX-1)=PY(JV,KLX-1)-ZBB*PX(JV,KLX)
          ENDDO
        ENDIF

        IF (KLX.GE.3) THEN
          DO JL=KLX-2,1,-1
            DO JV=1,KVX
              ZBB=PB(JV,JL)/PA(JV,JL)
              ZCC=PC(JV,JL)/PA(JV,JL)
              PX(JV,JL)=PY(JV,JL)
     &                 -ZBB*PX(JV,JL+1)-ZCC*PX(JV,JL+2)
            ENDDO
          ENDDO
        ENDIF

      ELSEIF (KT.EQ.2) THEN

        DO JV=1,KVX
          PX(JV,KLX)=PY(JV,KLX)/PA(JV,KLX)
        ENDDO

        IF (KLX.GE.2) THEN
          DO JV=1,KVX
            PX(JV,KLX-1)=(PY(JV,KLX-1)-PB(JV,KLX-1)*PX(JV,KLX))
     &                  /PA(JV,KLX-1)
          ENDDO
        ENDIF

        IF (KLX.GE.3) THEN
          DO JL=KLX-2,1,-1
            DO JV=1,KVX
              PX(JV,JL)=(PY(JV,JL)-PB(JV,JL)*PX(JV,JL+1)
     &                 -PC(JV,JL)*PX(JV,JL+2))/PA(JV,JL)
            ENDDO
          ENDDO
        ENDIF

      ELSEIF (KT.EQ.3) THEN

        PX(:,KLX)=PY(:,KLX)

        IF (KLX.GE.2) THEN
          DO JV=1,KVX
            ZBB=PB(JV,KLX-1)
            PX(JV,KLX-1)=PY(JV,KLX-1)-ZBB*PX(JV,KLX)
          ENDDO
        ENDIF

        IF (KLX.GE.3) THEN
          DO JL=KLX-2,1,-1
            DO JV=1,KVX
              ZBB=PB(JV,JL)
              ZCC=PC(JV,JL)
              PX(JV,JL)=PY(JV,JL)-ZBB*PX(JV,JL+1)-ZCC*PX(JV,JL+2)
            ENDDO
          ENDDO
        ENDIF

      ELSE
        CALL ABOR1('KT value in MXTURHD NOT IMPLEMENTED')
      ENDIF
!      ----------------------------------------------------------------

!*       2.    FINAL MEMORY TRANSFER.
!              ----------------------

      IF (LDMT) THEN
        PY(:,:)=PX(:,:)
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE MXTURHD


