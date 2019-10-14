      SUBROUTINE MAN_ORDERS(KMODE,KSTACK,KTAB,KINDEX,KNBELT)

!--------------------------------------------------------------------------
!  sous-programme de tri developpe par Le Genie des Carpates
!--------------------------------------------------------------------------

      USE PARKIND1, ONLY : JPRD
      USE YOMHOOK, ONLY : LHOOK, DR_HOOK

      IMPLICIT NONE

      INTEGER :: KNBELT
      INTEGER (KIND=8)  ::  KTAB(KNBELT),IA
      REAL(KIND=JPRD) :: ZHOOK_HANDLE
      INTEGER KMODE,KSTACK(KNBELT),KINDEX(KNBELT)
      INTEGER I,INDEXT,IR,ITEMP,IJ,IK,IL,ISTACK,J,JJ

      INTEGER,PARAMETER :: JPMX = 100

!--------------------------------------------------------------------------

      IF (LHOOK) CALL DR_HOOK('MAN_ORDERS',0,ZHOOK_HANDLE)

      DO J=1,KNBELT
        KINDEX(J) = J
      ENDDO
      ISTACK = 0
      IL     = 1
      IR     = KNBELT
      I      = 0

 1    IF ( IR-IL.LT.JPMX ) THEN
        DO J=IL+1,IR
          INDEXT = KINDEX(J)
          IA     = KTAB(INDEXT)
!cdir NOVECTOR
          DO JJ=J-1,1,-1
            IF ( KTAB(KINDEX(JJ)).LE.IA ) GOTO 2
            KINDEX(JJ+1) = KINDEX(JJ)
          ENDDO
          JJ = 0
 2        KINDEX(JJ+1) = INDEXT
        ENDDO
        IF ( ISTACK.EQ.0 ) GOTO 999
        IR     = KSTACK(ISTACK)
        IL     = KSTACK(ISTACK-1)
        ISTACK = ISTACK - 2
      ELSE
        IK           = (IL+IR) / 2
        ITEMP        = KINDEX(IK)
        KINDEX(IK)   = KINDEX(IL+1)
        KINDEX(IL+1) = ITEMP
        IF ( KTAB(KINDEX(IL+1)).GT.KTAB(KINDEX(IR)) ) THEN
          ITEMP        = KINDEX(IL+1)
          KINDEX(IL+1) = KINDEX(IR)
          KINDEX(IR)   = ITEMP
        ENDIF
        IF ( KTAB(KINDEX(IL)).GT.KTAB(KINDEX(IR)) ) THEN
          ITEMP        = KINDEX(IL)
          KINDEX(IL)   = KINDEX(IR)
          KINDEX(IR)   = ITEMP
        ENDIF
        IF ( KTAB(KINDEX(IL+1)).GT.KTAB(KINDEX(IL)) ) THEN
          ITEMP        = KINDEX(IL+1)
          KINDEX(IL+1) = KINDEX(IL)
          KINDEX(IL)   = ITEMP
        ENDIF
        I      = IL+1
        IJ     = IR
        INDEXT = KINDEX(IL)
        IA     = KTAB(INDEXT)
 3      CONTINUE
        I = I + 1
        IF ( KTAB(KINDEX(I)).LT.IA) GOTO 3
 4      CONTINUE
        IJ = IJ - 1
        IF ( KTAB(KINDEX(IJ)).GT.IA ) GOTO 4
        IF ( IJ.LT.I ) GOTO 5
        ITEMP      = KINDEX(I)
        KINDEX(I)  = KINDEX(IJ)
        KINDEX(IJ) = ITEMP
        GOTO 3
 5      KINDEX(IL) = KINDEX(IJ)
        KINDEX(IJ) = INDEXT
        ISTACK     = ISTACK + 2
        IF ( IR-I+1.GE.IJ-IL ) THEN
          KSTACK(ISTACK)   = IR
          KSTACK(ISTACK-1) = I
          IR = IJ - 1
        ELSE
          KSTACK(ISTACK)   = IJ - 1
          KSTACK(ISTACK-1) = IL
          IL = I
        ENDIF
      ENDIF
      GOTO 1

999   CONTINUE
      IF (LHOOK) CALL DR_HOOK('MAN_ORDERS',1,ZHOOK_HANDLE)

!--------------------------------------------------------------------------

      END
