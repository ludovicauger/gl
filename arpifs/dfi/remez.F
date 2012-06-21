      SUBROUTINE REMEZ(LDCAS)


      USE YOMOPF   , ONLY : JPNLX    ,NEXT     ,AD       ,AX       ,
     &            AY       ,ALPHO    ,GRID     ,FS       ,WT       ,
     &            R2PI     ,ADEV     ,NLEN     ,NGRID

#ifdef DOC

!**** *REMEZ* -  Remez exchange algorithm

!     Purpose : This subroutine implements the Remez exchange algorithm
!     -------   for the weighted Chebyshev approximation of a continuous
!               function with a sum of cosines. Inputs to the subroutine
!               are :
!                 a dense grid which replaces the frequency axis,
!                 the desired function on this grid,
!                 the weight function on the grid,
!                 the number of cosines,
!                 and the initial guess of the extremal frequencies.
!               The program minimizes the Chebyshev error by determining
!               the best location of the extremal frequencies (points of
!               maximum error) and then calculates the coefficients of
!               the best approximation.


!** Interface :
!   ----------
!              *CALL* *REMEZ(LDCAS)*

!              Explicit arguments :  LDCAS (Input) :  Special case
!              -------------------

!              Implicit arguments :  GRID,NEXT (I/O), FS,WT,NLEN (Input)
!              -------------------   ( common YOMOPF )


!     Externals : GEE
!     ---------

!     Reference :     Documentation of ARPEGE/ALADIN
!     ---------       HIRLAM Technical Report nr 10

!     Author :
!     ------

!     Modifications :
!     -------------
!        G. Radnoti : 93-01-20  copy and adaptation
!        D. Giard   : 95-04-07  splitting,doctor form,single precision

!----------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)


      REAL ZA(JPNLX+3),ZP(JPNLX+3),ZQ(JPNLX+3)
      REAL, EXTERNAL :: GEE

!  THE PROGRAM ALLOWS A MAXIMUM NUMBER OF ITERATIONS OF 25

      ITERMAX = 25
      ZDEV = -1.
      IZ = NLEN+1
      IZZ = NLEN+2

      DO JITER=1,ITERMAX

! COMPUTE AX,AY,AD,ADEV WITH THE NEW ORDERING / PARTITION OF FREQUENCIES

        NEXT(IZZ) = NGRID+1

        DO J=1,IZ
          AX(J) = COS( R2PI* GRID(NEXT(J)) )
        ENDDO

        DO J=1,IZ
          ZN = 1.
          ZT = AX(J)
          DO JJ=1,IZ
            IF (JJ.NE.J) ZN = 2.*ZN*(ZT-AX(JJ))
          ENDDO
          AD(J) = 1./ZN
        ENDDO

        ZN = 0.
        ZE = 0.
        IK = 1
        DO J=1,IZ
          IL = NEXT(J)
          ZT = AD(J)
          ZN = ZN + ZT*FS(IL)
          ZE = ZE + ZT*IK/WT(IL)
          IK = -IK
        ENDDO
        ADEV = ZN/ZE
        IDV = SIGN(1.,-ADEV)
        ADEV = ABS(ADEV)

        IK = IDV
        DO J=1,IZ
          IL = NEXT(J)
          AY(J) = FS(IL)+ADEV*IK/WT(IL)
          IK = -IK
        ENDDO

        IF (ADEV.LT.ZDEV) THEN
          WRITE(6,*) ' ******** FAILURE TO CONVERGE *********** '
          WRITE(6,*) ' PROBABLE CAUSE IS MACHINE ROUNDING ZERROR '
          WRITE(6,*) ' THE IMPULSE RESPONSE MAY BE CORRECT '
          WRITE(6,*) ' CHECK WITH A FREQUENCY RESPONSE '
          WRITE(6,*) ' **************************************** '
          GOTO 400
        ENDIF
        ZDEV = ADEV

        LLCHANGE = .FALSE.
        IN1 = NEXT(1)
        INZ = NEXT(IZ)
        ILOW = 0
        IUT = -IDV

!  SEARCH FOR THE EXTERMAL FREQUENCIES OF THE BEST APPROXIMATION.

        DO J=1,IZ

          IUP = NEXT(J+1)
          IL = NEXT(J)+1
          IUT = -IUT
          IF (J.EQ.2) ZC1 = ZCOMP
          ZCOMP = ADEV
          IF (IL.GE.IUP) THEN
            ZT = 0.
          ELSE
            ZERR = (GEE(IL,IZ)-FS(IL))*WT(IL)
            ZT = IUT*ZERR-ZCOMP
          ENDIF
          IF (ZT.GT.0.) THEN
            ZCOMP = IUT*ZERR
          ELSE
            IL=IL-1

 210        CONTINUE
            IL=IL-1
            IF (IL.GT.ILOW) THEN
              ZERR = (GEE(IL,IZ)-FS(IL))*WT(IL)
              ZT = IUT*ZERR-ZCOMP
              IF (ZT.GT.0.) THEN
                ZCOMP=IUT*ZERR
 220            CONTINUE
                IL=IL-1
                IF (IL.LE.ILOW) THEN
                  ZT = 0.
                ELSE
                  ZERR = (GEE(IL,IZ)-FS(IL))*WT(IL)
                  ZT = IUT*ZERR-ZCOMP
                ENDIF
                IF (ZT.GT.0.) THEN
                  ZCOMP = IUT*ZERR
                  GOTO 220
                ENDIF
                ILOW = NEXT(J)
                NEXT(J) = IL+1
                LLCHANGE = .TRUE.
                GOTO 200
              ELSEIF (LLCHANGE) THEN
                ILOW = NEXT(J)
                GOTO 200
              ELSE
                GOTO 210
              ENDIF
            ENDIF
            IL = NEXT(J)+1
            IF (LLCHANGE) GOTO 260

 240        CONTINUE
            IL = IL+1
            IF (IL.GE.IUP) THEN
              ILOW = NEXT(J)
              GOTO 200
            ENDIF
            ZERR = (GEE(IL,IZ)-FS(IL))*WT(IL)
            ZT = IUT*ZERR-ZCOMP
            IF (ZT.LE.0.) GOTO 240
            ZCOMP = IUT*ZERR

          ENDIF

 250      CONTINUE
          IL=IL+1
          IF (IL.GE.IUP) THEN
            ZT = 0.
          ELSE
            ZERR = (GEE(IL,IZ)-FS(IL))*WT(IL)
            ZT = IUT*ZERR-ZCOMP
          ENDIF
          IF (ZT.GT.0.) THEN
            ZCOMP = IUT*ZERR
            GOTO 250
          ENDIF

 260      CONTINUE
          NEXT(J) = IL-1
          ILOW = NEXT(J)
          LLCHANGE = .TRUE.

  200     continue
        ENDDO

        J = IZZ
        ZCZ = ZCOMP
        IN1 = MIN(NEXT(1),IN1)
        INZ = MAX(NEXT(IZ),INZ)
        IUT1 = IUT
        IUT = -IDV
        IL = 0
        IUP = IN1
        ZCOMP = ZCZ*(1.00001)
        ILUCK = 1

 310    CONTINUE
        IL = IL+1
        IF (IL.GE.IUP) THEN
          ILUCK=2
          GOTO 325
        ENDIF
        ZERR = (GEE(IL,IZ)-FS(IL))*WT(IL)
        ZT = IUT*ZERR-ZCOMP
        IF (ZT.LE.0.) GOTO 310
        ZCOMP = IUT*ZERR
        J = IZZ

 315    CONTINUE
        IL=IL+1
        IF (IL.GE.IUP) THEN
          ZT = 0.
        ELSE
          ZERR = (GEE(IL,IZ)-FS(IL))*WT(IL)
          ZT = IUT*ZERR-ZCOMP
        ENDIF
        IF (ZT.GT.0.) THEN
          ZCOMP = IUT*ZERR
          GOTO 315
        ENDIF
        NEXT(J) = IL-1
        ILOW = IL-1
        LLCHANGE = .TRUE.

 320    CONTINUE
        IF (ILUCK.GT.2) GOTO 360
        ZC1 = MAX(ZCOMP,ZC1)
        IN1 = NEXT(IZZ)

 325    CONTINUE
        IL = NGRID+1
        ILOW = INZ
        IUT = -IUT1
        ZCOMP = ZC1*(1.00001)

 330    CONTINUE
        IL = IL-1
        IF (IL.LE.ILOW) GOTO 340
        ZERR = (GEE(IL,IZ)-FS(IL))*WT(IL)
        ZT = IUT*ZERR-ZCOMP
        IF (ZT.LE.0.) GOTO 330
        J = IZZ
        ZCOMP = IUT*ZERR
        ILUCK = ILUCK+2

 335    CONTINUE
        IL=IL-1
        IF (IL.LE.ILOW) THEN
          ZT = 0.
        ELSE
          ZERR = (GEE(IL,IZ)-FS(IL))*WT(IL)
          ZT = IUT*ZERR-ZCOMP
        ENDIF
        IF (ZT.GT.0.) THEN
          ZCOMP = IUT*ZERR
          GOTO 335
        ENDIF
        ILOW = NEXT(J)
        NEXT(J) = IL+1
        LLCHANGE = .TRUE.
        GOTO 320

 340    CONTINUE
        IF (ILUCK.EQ.2) GOTO 380
        DO J=1,NLEN
          NEXT(IZZ-J) = NEXT(IZ-J)
        ENDDO
        NEXT(1) = IN1
        IF ( JITER.LT.ITERMAX) GOTO 100
 360    CONTINUE
        IN=NEXT(IZZ)
        DO J=1,NLEN
          NEXT(J) = NEXT(J+1)
        ENDDO
        NEXT(IZ) = IN
        IF (JITER.LT.ITERMAX) GOTO 100
 380    CONTINUE
        IF (.NOT.LLCHANGE) GOTO 400

  100   continue
      ENDDO

!  CALCULATION OF THE COEFFICIENTS OF THE BEST APPROXIMATION
!  USING THE INVERSE DISCRETE FOURIER TRANSFORM.

  400 CONTINUE

      IM1 = NLEN-1
      ZEPS = 1.E-6
      ZG1 = GRID(1)
      AX(IZZ) = -2.
      ZCN = 2*NLEN-1
      ZDF = 1./ZCN
      IL = 1
      IF (.NOT.LDCAS) THEN
        ZT = COS(R2PI*GRID(1))
        ZN = COS(R2PI*GRID(NGRID))
        ZAA = 2./(ZT-ZN)
        ZBB = -(ZT+ZN)/(ZT-ZN)
      ENDIF

      DO J=1,NLEN

        ZFT = (J-1)*ZDF
        ZXT = COS(R2PI*ZFT)
        IF (.NOT.LDCAS) THEN
          ZXT = (ZXT-ZBB)/ZAA
          ZFT = ACOS(ZXT)/R2PI
        ENDIF
 420    CONTINUE
        ZXE = AX(IL)
        ZSIGN = SIGN(1.,ZXT-ZXE)
        IF (ZSIGN*(ZXT-ZXE).LT.ZEPS) THEN
          ZA(J) = AY(IL)
        ELSEIF (ZXT.GT.ZXE) THEN
          GRID(1) = ZFT
          ZA(J) = GEE(1,IZ)
        ELSE
          IL = IL+1
          GOTO 420
        ENDIF
        IF (IL.GT.1) IL = IL-1

      ENDDO

      GRID(1) = ZG1
      ZE = R2PI/ZCN

! OUTPUT (USED TO COMPUTE WEIGHTS)

      DO J=1,NLEN
        ZT = 0.
        ZN = (J-1)*ZE
        IF (IM1.GE.1) THEN
          DO JK=1,IM1
            ZT = ZT + ZA(JK+1)*COS(ZN*JK)
          ENDDO
        ENDIF
        ZT = 2.*ZT+ZA(1)
        ALPHO(J) = ZT
      ENDDO

      ALPHO(1) = ALPHO(1)/ZCN
      DO J=2,NLEN
        ALPHO(J) = 2*ALPHO(J)/ZCN
      ENDDO

      IF (.NOT.LDCAS) THEN
        ZP(1) = 2.*ALPHO(NLEN)*ZBB+ALPHO(IM1)
        ZP(2) = 2.*ZAA*ALPHO(NLEN)
        ZQ(1) = ALPHO(NLEN-2)-ALPHO(NLEN)
        DO J=2,IM1
          IF (J.EQ.IM1) THEN
            ZAA = .5*ZAA
            ZBB = .5*ZBB
          ENDIF
          ZP(J+1) = 0.
          DO JK=1,J
            ZA(JK) = ZP(JK)
            ZP(JK) = 2.*ZBB*ZA(JK)
          ENDDO
          ZP(2) = ZP(2) + 2.*ZAA*ZA(1)
          DO JK=1,J-1
            ZP(JK) = ZP(JK) + ZQ(JK) + ZAA*ZA(JK+1)
          ENDDO
          DO JK=3,J+1
            ZP(JK) = ZP(JK) + ZAA*ZA(JK-1)
          ENDDO
          IF (J.LT.IM1) THEN
            DO JK=1,J
              ZQ(JK) = -ZA(JK)
            ENDDO
            ZQ(1) = ZQ(1) + ALPHO(IM1-J)
          ENDIF
        ENDDO
        DO J=1,NLEN
          ALPHO(J) = ZP(J)
        ENDDO

      ELSEIF(NLEN.LE.3) THEN
        ALPHO(NLEN+1) = 0.
        ALPHO(NLEN+2) = 0.
      ENDIF

      RETURN
      END SUBROUTINE REMEZ
