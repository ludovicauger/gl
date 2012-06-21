      SUBROUTINE COVINTP(KULOUT,PCV1,KN1,P1,PCV2,KN2,P2,PEPS,PBLH)

#ifdef DOC

!     *COVINTP* - Interpolation/extrapolation of vertical covariance matrix.

!     Purpose : Manage geometry changes for error covariances.
!     ---------

!     Interface : CALL COVINTP(...)
!     -----------

!     Explicit arguments :
!     --------------------
!     Input : KULOUT,PCV1,KN1,P1,PCV2,KN2,P2,PEPS,PBLH
!         KULOUT = output unit number 
!         PCV1(KN1,KN1) = cov matrix to interpolate from, on levels P1(KN1)
!         PEPS = threshold to decide if a P2 value is already an old one
!               (if it is less than eps away from a p1 value, and only one)
!         PBLH = height of the PBL in P units. if we have to extrapolate
!          from a bottom level which is lower than the assumed PBL height,
!          we do not set cross-correls to zero, we rather extrapolate the
!          lowest available cross-correls with a slight damping.

!     Output : PCV2
!         PCV2(KN2,KN2) = cov matrix to interpolate to, on levels P2(KN1)

!     (intermediate by-product which can be used as output :
!         ZCWK(KN1+KN2,KN1+KN2) = intermediate matrix with covs interpolated
!                       on all OLD P1(KN1) and new P2(KN2) values  )


!     Method :
!     --------
!          We follow the first diagonal and we preserve the positive
!     definiteness, even across widely separated levels.
!     Read the comments below.
!      a. Build a big matrix on the union of old and new levels. Fill
!     with old values wherever possible.
!      b. For each new value, find the smallest surrounding rectangle
!     defined on old levels. If extrapolation is necessary, define
!     dummy values on the boundaries of matrix.
!      c. For each rectangle, perform a linear interpolation in the
!     surrounding rectangle triangle defined by NW-SE diagonal, so
!     that the matrix diagonal is interpolated using only diagonal
!     values (i.e. it remains 1 if it is a correlation matrix).
!      d. if PBLH>0., correct the extrapolation on the bottom & right
!     so that the cross-covariances are kept high (i.e. PBL mixing)
!     (in the stratosphere we extrapolate them towards zero = no mixing)

!        Note : all levels have to be between 1e-20 and 1e20

!     Externals: None.
!     ----------

!     Author : Francois Bouttier *ECMWF* 96-01-17
!     --------

!     Modifications :
!     ---------------
!     ------------------------------------------------------------------
#endif
      IMPLICIT NONE

      INTEGER,INTENT(IN) :: KN1,KN2,KULOUT
      REAL,INTENT(IN)    :: PCV1(KN1,KN1),P1(KN1),P2(KN2),PEPS,PBLH
      REAL,INTENT(OUT)   :: PCV2(KN2,KN2)

      INTEGER :: IOLD(KN2),IFLG(KN1+KN2),IDX(KN1+KN2)
      INTEGER :: J1,J2,JI,JJ,JL,JJJ
      INTEGER :: INBNEW,IMATCH,ILEVOLD,IP1,IP2,IPI,IPJ
      INTEGER :: IUP,IDWN,ILFT,IRGT,ILOW
      REAL :: ZCWK(KN1+KN2,KN1+KN2),ZPWK(KN1+KN2)
      REAL :: ZLAST,ZP1,ZP2,ZL,ZPLFT,ZPRGT,ZPUP,ZPDWN,ZNW,ZSE,ZNE,ZSW
      REAL :: ZDXR,ZDYR,ZDXM,ZDYM,ZSIN,ZCC,ZALP,ZBET,ZRED,ZLAMB
!-----------------------------------------------------------

!          1. Check parameters, P ordering, novelness of P2

!       WARNING: It is up to the user to check for PCV1 positiveness
!                and symmetry (this routine does not care)
      IF (PEPS.LT.1.E-20)THEN
        WRITE(KULOUT,*)'ERROR COVINTP - Too small PEPS=',PEPS
        CALL ABOR1('COVINTP')
      ENDIF
      IF((KN1.LT.1).OR.(KN2.LT.2))THEN
        WRITE(KULOUT,*)
     &   'ERROR COVINTP - Too small KN1=',KN1,' or KN2=',KN2
        CALL ABOR1('COVINTP')
      ENDIF
      DO JL=1,KN1-1
        IF(P1(JL+1).LE.P1(JL))THEN
          WRITE(KULOUT,*)'ERROR COVINTP - Invalid P1(',JL,')=',P1(JL),
     &             ' vs. P1(',JL+1,')=',P1(JL+1)
          CALL ABOR1('COVINTP')
        ENDIF
      ENDDO
      DO J2=1,KN2-1
        IF(P2(J2+1).LE.P2(J2))THEN
          WRITE(KULOUT,*)'ERROR COVINTP - Invalid P2(',J2,')=',P2(J2),
     &           ' vs. P2(',J2+1,')=',P2(J2+1)
          CALL ABOR1('COVINTP')
        ENDIF
      ENDDO

      INBNEW=0
      DO J2=1,KN2
        IMATCH=0
        ILEVOLD=0
        DO J1=1,KN1
          IF(ABS(P1(J1)-P2(J2)).LT.PEPS)THEN
            IMATCH=IMATCH+1
            ILEVOLD=J1
          ENDIF
        ENDDO
        IOLD(J2)=ILEVOLD
        INBNEW=INBNEW+IMATCH
        IF(IMATCH.GT.1)THEN
          WRITE(KULOUT,*)
     &     'ERROR COVINTP-Levels too close or PEPS too big:',
     &     ' PEPS=',PEPS,' P1=',(P1(J1),J1=1,KN1)
          CALL ABOR1('COVINTP')
        ENDIF
      ENDDO

      WRITE(KULOUT,*)'COVINTP input ok. There are ',INBNEW,
     &       ' old levels out of ',KN2
      IF((P2(1).LT.P1(1)-PEPS).OR.(P2(KN2).GT.P1(KN1)+PEPS))THEN
        WRITE(KULOUT,*)
     &   'There will be some extrapolation: correls go to ',
     &   'zero, first diagonal is preserved.'
      ELSE
        WRITE(KULOUT,*)'There is no extrapolation to do.'
      ENDIF
!     -------------------------------------------------------------

!               2. Fill zwk matrix with old coeffs

!        2.1 Initialize

      DO JI=1,KN1+KN2
        DO JJ=1,KN1+KN2
          ZCWK(JI,JJ)=0.
        ENDDO
      ENDDO

!        2.2 Make global ordered level list with flag array

      IP1=1
      IP2=1
      ZLAST=-1.E20
      DO JL=1,KN1+KN2
        IF(IP1.LE.KN1)THEN
          ZP1=P1(IP1)
        ELSEIF(IP1.EQ.KN1+1)THEN
          ZP1=1.E20
        ELSE
          WRITE(KULOUT,*)'ERROR COVINTP Internal error IP1=',IP1
          CALL ABOR1('COVINTP')
        ENDIF
        IF(IP2.LE.KN2)THEN
          ZP2=P2(IP2)
        ELSEIF(IP2.EQ.KN2+1)THEN
          ZP2=1.E20
        ELSE
          WRITE(KULOUT,*)'ERROR COVINTP Internal error IP2=',IP2
          CALL ABOR1('COVINTP')
        ENDIF
        IF(ZP1.LT.ZP2)THEN
!             Elect next level from list 1 (->FLG=1, IDX=LEV1)
          IFLG(JL)=1
          IDX(JL)=IP1
          ZLAST=ZP1
          IP1=IP1+1
        ELSE
!             Elect next level from list 2
          IF(IOLD(IP2).NE.0)THEN
!               Old level-> FLG=0,IDX=Matchinglevel1
            IFLG(JL)=0
            IDX(JL)=IOLD(IP2)
          ELSE
!               New level-> FLG=2,IDX=LEV2
            IFLG(JL)=2
            IDX(JL)=IP2
          ENDIF
          ZLAST=ZP2
          IP2=IP2+1
        ENDIF
      ENDDO

!        2.3 Process flag=(1or0,1or0): Copy PCV1 coeffs to P1 levels
!                                  or assimilated
      DO JI=1,KN1+KN2
        DO JJ=1,KN1+KN2
          IF((IFLG(JI).NE.2).AND.(IFLG(JJ).NE.2))THEN
            IF(IDX(JI).GT.KN1) 
     &       WRITE(KULOUT,*)'COVINTP ERROR: IDXJI=',IDX(JI)
            IF(IDX(JJ).GT.KN1)
     &        WRITE(KULOUT,*)'COVINTP ERROR: IDXJJ=',IDX(JJ)
            ZCWK(JI,JJ)=PCV1(IDX(JI),IDX(JJ))
          ENDIF
        ENDDO
      ENDDO
!           Fill ZPWK array
      DO JJ=1,KN1+KN2
        IF(IFLG(JJ).EQ.2)THEN
          ZPWK(JJ)=P2(IDX(JJ))
        ELSE
          ZPWK(JJ)=P1(IDX(JJ))
        ENDIF
      ENDDO
!       Now all remaining coeffs have to be interpolated on new levels
!     ----------------------------------------------------------------

!                  3. Interpolate new coefficients

      IUP=0
      LINES_LOOP : DO JI=1,KN1+KN2
!       3.0.1 Prepare Up PCV1 index
        IF(IFLG(JI).NE.2) IUP=JI
!       3.0.2 Prepare Down PCV1 index
        IDWN=KN1+KN2+1
        DO JL=KN1+KN2,1,-1
          IF((IFLG(JL).NE.2).AND.(JL.GT.JI)) IDWN=JL
        ENDDO

        ILFT=0
        COLUMNS_LOOP : DO JJ=1,KN1+KN2
!         3.0.3 Prepare Left PCV1 index
          IF(IFLG(JJ).NE.2) ILFT=JJ
!         3.0.4 Prepare Right PCV1 index
          IRGT=KN1+KN2+1
          DO JJJ=KN1+KN2,1,-1
            IF((IFLG(JJJ).NE.2).AND.(JJJ.GT.JJ)) IRGT=JJJ
          ENDDO
!         Here ILFT,IRGT,IUP,IDWN are PCV1-filled vals around JI,JJ        
          IF((IUP.GT.JI).OR.(IDWN.LT.JI)
     &       .OR.(ILFT.GT.JJ).OR.(IRGT.LT.JJ)) THEN
            WRITE(KULOUT,*)
     &       'COVINTP ERROR surround=',ILFT,JI,IRGT,IUP,JJ,IDWN
            CALL ABOR1('COVINTP')
          ENDIF

!          3.1 Horizontal interpolation

          IF((IFLG(JI).NE.2).AND.(IFLG(JJ).EQ.2))THEN
            IF((ILFT.GE.JJ).OR.(IRGT.LE.JJ))
     &         WRITE(KULOUT,*)'COVINTP ERROR horiz I=',ILFT,JI,IRGT
            IF(ILFT.EQ.0)THEN
!             Leftwards extrapolation towards zero
              ZCWK(JI,JJ)=ZCWK(JI,IRGT)*P2(IDX(JJ))/P1(IDX(IRGT))
            ELSEIF(IRGT.EQ.KN1+KN2+1)THEN
!             Rightwards extrapolation towards zero
              ZCWK(JI,JJ)=ZCWK(JI,ILFT)/P2(IDX(JJ))*P1(IDX(ILFT))
            ELSE
!             True interpolation
              ZL=(P2(IDX(JJ))-P1(IDX(ILFT)))
     &           /(P1(IDX(IRGT))-P1(IDX(ILFT)))
              IF((ZL.LT.0.).OR.(ZL.GT.1.))
     &     WRITE(KULOUT,*)
     &      'COVINTP horiz int.err JI=',JI,' JJ=',JJ,' ZL=',ZL
              ZCWK(JI,JJ)=(1.-ZL)*ZCWK(JI,ILFT)+ZL*ZCWK(JI,IRGT)
            ENDIF

!            3.2 Vertical interpolation

          ELSEIF((IFLG(JI).EQ.2).AND.(IFLG(JJ).NE.2))THEN
            IF((IUP.GE.JI).OR.(IDWN.LE.JI))
     &         WRITE(KULOUT,*)'COVINTP ERROR vert j=',IUP,JJ,IDWN
            IF(IUP.EQ.0)THEN
!             Upwards extrapolation towards zero
              ZCWK(JI,JJ)=ZCWK(IDWN,JJ)*P2(IDX(JI))/P1(IDX(IDWN))
            ELSEIF(IDWN.EQ.KN1+KN2+1)THEN
!             Downwards extrapolation towards zero
              ZCWK(JI,JJ)=ZCWK(IUP,JJ)/P2(IDX(JI))*P1(IDX(IUP))
            ELSE
!             True interpolation
              ZL=(ZPWK(JI)-ZPWK(IUP))/(ZPWK(IDWN)-ZPWK(IUP))
              IF((ZL.LT.0.).OR.(ZL.GT.1.))  WRITE(KULOUT,*)
     &        'COVINTP vert int.error JI=',JI,' JJ=',JJ,' ZL=',ZL
              ZCWK(JI,JJ)=(1.-ZL)*ZCWK(IUP,JJ)+ZL*ZCWK(IDWN,JJ)
            ENDIF

!           3.3 Triangular interpolation

          ELSEIF((IFLG(JI).EQ.2).AND.(IFLG(JJ).EQ.2))THEN

!           3.3.1 Provide surrounding values in any of 9 cases to define
!           surrounding rectangle: 4 cov, 4 P, including extrapolation.

!                 +--> right (JJ)
!                 |      NW corner  |  Top margin  |  NE corner
!                 V            -----|--------------|------
!               down   Left margin  |   Interior   |  Right margin
!               (JI)           -----|--------------|------
!                        SW corner  |Bottom margin |  SE corner

            IF(ILFT.EQ.0)THEN
!             Left extrapolation
              ZPLFT=ZPWK(1)
              ZPRGT=ZPWK(IRGT)
              IF(IUP.EQ.0)THEN
!               Topleft corner - note NW special treatment
                ZPUP=ZPWK(1)
                ZPDWN=ZPWK(IDWN)
                ZNW=ZCWK(IRGT,IDWN)
                ZSE=ZCWK(IRGT,IDWN)
                ZNE=0.
                ZSW=0.
              ELSEIF(IDWN.EQ.KN1+KN2+1)THEN
!               Downleft corner
                ZPUP=ZPWK(IUP)
                ZPDWN=ZPWK(KN1+KN2)
                ZNW=0.
                ZSE=0.
                ZNE=ZCWK(IRGT,IUP)
                ZSW=0.
              ELSE
!               Generic left margin
                ZPUP=ZPWK(IUP)
                ZPDWN=ZPWK(IDWN)
                ZNW=0.
                ZSE=ZCWK(IRGT,IDWN)
                ZNE=ZCWK(IRGT,IUP)
                ZSW=0.
              ENDIF
            ELSEIF(IRGT.EQ.KN1+KN2+1)THEN
!             Right extrapolation
              ZPRGT=ZPWK(KN1+KN2)
              ZPLFT=ZPWK(ILFT)
              IF(IUP.EQ.0)THEN
!               Topright corner
                ZPUP=ZPWK(IDWN)-1.
                ZPDWN=ZPWK(IDWN)
                ZNW=0.
                ZSE=0.
                ZNE=0.
                ZSW=ZCWK(ILFT,IDWN)
              ELSEIF(IDWN.EQ.KN1+KN2+1)THEN
!               Downrightcorner - note SE special treatment
                ZPUP=ZPWK(IUP)
                ZPDWN=ZPWK(KN1+KN2)
                ZNW=ZCWK(ILFT,IUP)
                ZSE=ZCWK(ILFT,IUP)
                ZNE=0.
                ZSW=0.
              ELSE
!               Generic right margin
                ZPUP=ZPWK(IUP)
                ZPDWN=ZPWK(IDWN)
                ZNW=ZCWK(ILFT,IUP)
                ZSE=0.
                ZNE=0.
                ZSW=ZCWK(ILFT,IDWN)
              ENDIF
            ELSE
!             No left-right extrapolation
              ZPLFT=ZPWK(ILFT)
              ZPRGT=ZPWK(IRGT)
              IF(IUP.EQ.0)THEN
!               Generic top margin
                ZPUP=ZPWK(1)
                ZPDWN=ZPWK(IDWN)
                ZNW=0.
                ZSE=ZCWK(IRGT,IDWN)
                ZNE=0.
                ZSW=ZCWK(ILFT,IDWN)
              ELSEIF(IDWN.EQ.KN1+KN2+1)THEN
!               Generic bottom margin
                ZPUP=ZPWK(IUP)
                ZPDWN=ZPWK(KN1+KN2)
                ZNW=ZCWK(ILFT,IUP)
                ZSE=0.
                ZNE=ZCWK(IRGT,IUP)
                ZSW=0.
              ELSE
!               Interior rectangle
                ZPUP=ZPWK(IUP)
                ZPDWN=ZPWK(IDWN)
                ZNW=ZCWK(ILFT,IUP)
                ZSE=ZCWK(IRGT,IDWN)
                ZNE=ZCWK(IRGT,IUP)
                ZSW=ZCWK(ILFT,IDWN)
              ENDIF
            ENDIF

!           3.3.2 Find out which kind of triangle to use
!           Compute sine of angle (NW-SW),(NW,point)=VR,VM

            ZDXR=ZPRGT-ZPLFT
            ZDYR=ZPDWN-ZPUP
            ZDXM=ZPWK(JJ)-ZPLFT
            ZDYM=ZPWK(JI)-ZPUP
            ZSIN=-ZDXR*ZDYM+ZDYR*ZDXM
            IF(ZSIN.GE.0.)THEN
!             We are in northeastern triangle
              ZCC=ZNE
              ZALP=(ZPRGT-ZPWK(JJ))/(ZPRGT-ZPLFT)
              ZBET=(ZPWK(JI)-ZPUP)/(ZPDWN-ZPUP)
            ELSE
!             We are in southwestern triangle
              ZCC=ZSW
              ZALP=(ZPDWN-ZPWK(JI))/(ZPDWN-ZPUP)
              ZBET=(ZPWK(JJ)-ZPLFT)/(ZPRGT-ZPLFT)
            ENDIF

!           3.3.3 Interpolate using barycentric coords
!                  M=ZALP.A+ZBET.B+(1-ZALP-ZBET).C

            ZCWK(JI,JJ)=ZALP*ZNW+ZBET*ZSE+(1.-ZALP-ZBET)*ZCC
!        ----These lines are left for debugging----
!        ZCWK(JI,JJ)=0.
!        IF((JI.EQ.12).AND.(JJ.EQ.41))THEN
!        PRINT*,'#DBG# index I=',IUP,JI,IDWN,' P=',ZPUP,ZPWK(JI),ZPDWN
!        PRINT*,'#DBG# index J=',ILFT,JJ,IRGT,' P=',ZPLFT,ZPWK(JJ),ZPRGT
!        PRINT*,'#DBG# covs=',ZNW,ZSE,ZNE,ZSW
!        PRINT*,'#DBG# alp=',ZALP,' BET=',ZBET,'SIN=',ZSIN,'CC=',ZCC
!        PRINT*,'#DBG# zwk=',ZCWK(JI,JJ)
!        ENDIF
!        CALL ABOR1('COVINTP')
!        ------------------------------------------
            IF((ZALP.LT.0.).OR.(ZALP.GT.1.)
     &         .OR.(ZBET.LT.0.).OR.(ZBET.GT.1.))THEN
              WRITE(KULOUT,*)'ERROR COVINTP alpha=',ZALP,' beta=',ZBET,
     &               ', JI=',JI,' JJ=',JJ
              CALL ABOR1('COVINTP')
            ENDIF
          ELSE
!           That case has already been considered in loop 231
          ENDIF
        ENDDO COLUMNS_LOOP
      ENDDO LINES_LOOP

!        3.5 PBL treatment (overwrites previous interpolations)

!       If there is downward extrapolation over less than PBL height
      IF((IFLG(KN1+KN2).EQ.2).AND.((P2(KN2)-P1(KN1)).LT.PBLH))THEN
        WRITE(KULOUT,*)'Special extrapolation in the PBL is done'
!         Find lowest P1 level to extrapolate from
        ILOW=999
        DO JJ=1,KN1+KN2
          IF(IFLG(JJ).EQ.1) ILOW=JJ
        ENDDO
        IF(ILOW.EQ.999)THEN
          WRITE(KULOUT,*)'COVINTP ERROR In search for PBL level'
          CALL ABOR1('COVINTP')
        ENDIF
        WRITE(KULOUT,*)
     &   '  Downwards from level KN1=',ILOW,' P1=',ZPWK(ILOW)
!         Duplicate lowest P1 covariances with slight damping
!         Warning : positive definiteness is not guaranteed now
        DO JJ=ILOW+1,KN1+KN2
          ZRED=ZPWK(ILOW)/ZPWK(JJ)
          DO JI=1,ILOW
            ZCWK(JJ,JI)=ZCWK(ILOW,JI)*ZRED
            ZCWK(JI,JJ)=ZCWK(JI,ILOW)*ZRED
          ENDDO
          IF(JJ.GT.ILOW+1)THEN
!           Cater for small triangle near diagonal
            DO JI=ILOW+1,JJ-1
              ZLAMB=(ZPWK(JI)-ZPWK(ILOW))/(ZPWK(JJ)-ZPWK(ILOW))
              ZCWK(JJ,JI)=(1.-ZLAMB)*ZCWK(JJ,ILOW)+ZLAMB*1.
              ZCWK(JI,JJ)=(1.-ZLAMB)*ZCWK(ILOW,JJ)+ZLAMB*1.
            ENDDO
          ENDIF
        ENDDO
      ENDIF
!     ------------------------------------------------------------------

!        4. Extract submatrix PCV2

      IPI=1
      DO JI=1,KN1+KN2
        IF((IFLG(JI).EQ.0).OR.(IFLG(JI).EQ.2))THEN
!         Then JI is a PCV2 line
          IPJ=1
          DO JJ=1,KN1+KN2
            IF((IFLG(JJ).EQ.0).OR.(IFLG(JJ).EQ.2))THEN
!             Then JJ is a PCV2 column
              PCV2(IPI,IPJ)=ZCWK(JI,JJ)
              IPJ=IPJ+1
            ENDIF
          ENDDO
          IPI=IPI+1
        ENDIF
      ENDDO
      IF((IPI.NE.KN2+1).OR.(IPJ.NE.KN2+1))THEN
        WRITE(KULOUT,*)'COVINTP ERROR Internal PB(411) IPI='
     &         ,IPI,' IPJ=',IPJ
        CALL ABOR1('COVINTP')
      ENDIF
!-----------------------------------------------------------------------

      RETURN
      END SUBROUTINE COVINTP


