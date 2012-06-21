      SUBROUTINE CORCONX(PDG,PCHA)

!**** *CORCONX* - Compute number of connex components of correl fields

!     Purpose.
!     --------
!           Global characterization of the correlations in the EKF

!**   Interface.
!     ----------
!        *CALL* *CORCONX(PDG:input,PCHA:output)

!     Explicit arguments :
!     --------------------
!        PDG(NDLON,NDGL,NDLON,NDGL) input correlations
!        PCHA(NDLON,NDGL) output field of number of connex components

!     Implicit arguments :
!     --------------------
!        THRESCO threshold to define the components (YOMKAL)

!     Method.
!     -------
!      Connex components for correlation structure functions in
!      physical space are defined as the number of areas with
!      absolute correlation greater than THRESCO
!      (to avoid non-significant features for assimilation)
!      which are separated by a closed border.
!      the identification of one connex components associated
!      with one random point is done by a recursive algorithm:
!       1-initialize a work array by marking the points which are
!         not of the sign of the reference point : marked points
!         are 'borders'.
!       2-in a last-in first-out stack, push the unmarked neighbors
!         of the point and unmark it.
!       3-pull next point from the stack. If it exists, goto 2.
!         if not,then connex component has been marked.
!      Connex components are counted by successively marking all
!      points from another array contaning correlations greater
!      than the threshold. Their number for each point is
!      recorded in a field.

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        Francois Bouttier *Meteo-France*

!     Modifications.
!     --------------
!        Original : 91-11-22 Francois Bouttier
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDLON
      USE YOMLUN   , ONLY : NULOUT
      USE YOMKAL   , ONLY : THRESCO

      IMPLICIT LOGICAL(L)
      REAL PDG(NDLON,NDGL,NDLON,NDGL), PCHA(NDLON,NDGL)
      INTEGER ITRA(NDLON,NDGL),ISTAX(NDLON*NDGL*2),ISTAY(NDLON*NDGL*2)
!     ------------------------------------------------------------------

!*      1.Initializations.
!         ----------------

      WRITE(NULOUT,*)'COMPUTING CONNEX COMPONENTS WITH THRESCO=',THRESCO
      DO J1=1,NDLON
        DO J2=1,NDGL

!        1.1 Initialization of work matrix

!       -1/0/1 depending on threshold
          DO J3=1,NDLON
            DO J4=1,NDGL
              ITRA(J3,J4)=0
              IF (PDG(J1,J2,J3,J4).LT.-THRESCO) ITRA(J3,J4)=-1
              IF (PDG(J1,J2,J3,J4).GT.THRESCO) ITRA(J3,J4)=1
            ENDDO
          ENDDO

!        1.2 Look for all non-zero scalars = connex comp elements

          ICOUNT=0
          DO J3=1,NDLON
            DO J4=1,NDGL
              IF (ITRA(J3,J4).NE.0) THEN
                ICOUNT=ICOUNT+1

!          1.2.2 Initializing the connex-scanning algorithm

                IX0=J3
                IY0=J4
                ISTART=ITRA(IX0,IY0)
                ISTACK=1
                ISTAX(ISTACK)=IX0
                ISTAY(ISTACK)=IY0

!          1.2.3 Push the analog neighbors onto stack

123             CONTINUE
                IF (ISTACK.LT.NDLON*NDGL*2-4) THEN
!         east-west periodic, meridian continuity across poles
!         eastern neighbor
                  IX=IX0+1
                  IY=IY0
                  IF (IX.GT.NDLON) IX=1
                  IF (ITRA(IX,IY).EQ.ISTART) THEN
                    ISTACK=ISTACK+1
                    ISTAX(ISTACK)=IX
                    ISTAY(ISTACK)=IY
                  ENDIF
!         western neighbor
                  IX=IX0-1
                  IY=IY0
                  IF (IX.LT.1) IX=NDLON
                  IF (ITRA(IX,IY).EQ.ISTART) THEN
                    ISTACK=ISTACK+1
                    ISTAX(ISTACK)=IX
                    ISTAY(ISTACK)=IY
                  ENDIF
!         northern neighbor
                  IX=IX0
                  IY=IY0+1
                  IF (IY.GT.NDGL) THEN
                    IY=NDGL
                    IF (IX.LE.NDLON/2) THEN
                      IX=IX+NDLON/2
                    ELSE
                      IX=IX-NDLON/2
                    ENDIF
                  ENDIF
                  IF (ITRA(IX,IY).EQ.ISTART) THEN
                    ISTACK=ISTACK+1
                    ISTAX(ISTACK)=IX
                    ISTAY(ISTACK)=IY
                  ENDIF
!         southern neighbor
                  IX=IX0
                  IY=IY0-1
                  IF (IY.LT.1) THEN
                    IY=1
                    IF (IX.LE.NDLON/2) THEN
                      IX=IX+NDLON/2
                    ELSE
                      IX=IX-NDLON/2
                    ENDIF
                  ENDIF
                  IF (ITRA(IX,IY).EQ.ISTART) THEN
                    ISTACK=ISTACK+1
                    ISTAX(ISTACK)=IX
                    ISTAY(ISTACK)=IY
                  ENDIF
!*        full stack exception
                ELSE
                  PRINT*,'FULL STACK ERROR IN CORCON: ISTACK=',ISTACK
                  CALL ABOR1('CORCONX: ABOR1 CALLED')
                ENDIF

!          1.2.4 unmark processed point

                ITRA(IX0,IY0)=0

!         1.2.5 process neighbors if existent

                IF (ISTACK.GT.1) THEN
                  IX0=ISTAX(ISTACK)
                  IY0=ISTAY(ISTACK)
                  ISTACK=ISTACK-1
                  GOTO 123
                ENDIF

!         1.2.6 The connex component has been reset to zero

              ENDIF
            ENDDO
          ENDDO

!       1.3 Store the total number of components as a field element

          PCHA(J1,J2)=REAL(ICOUNT)
        ENDDO
      ENDDO

!*       2.4 Write field and diagnostics on disk

      WRITE(NULOUT,*) 'SUBROUTINE CORCONX COMPLETED.'

      RETURN
      END SUBROUTINE CORCONX
