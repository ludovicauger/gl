      SUBROUTINE SUEFPG3(KGP,PLA,PLO,PGM,PNORX,PNORY,KFPRGPG,LDPOSHOR)

      USE YOMLUN   , ONLY : NULOUT
      USE YOMDIM   , ONLY : NDLUNG   ,NDLUXG   ,NDGUNG   ,NDGUXG
      USE YEMGEO   , ONLY : EDELX    ,EDELY
      USE YOMFPC   , ONLY : CFPFMT
      USE YEMFPG   , ONLY : NFPLOC
      USE YOMCT0   , ONLY : LALLOPR

#ifdef DOC

!**** *SUEFPG3*  - INITIALIZE OUTPUT GEOMETRY (Full-POS)

!     PURPOSE.
!     --------
!        To select the output points that are inside the domain of the model

!**   INTERFACE.
!     ----------
!       *CALL* *SUEFPG3*

!        EXPLICIT ARGUMENTS
!        --------------------
!         INPUT : 
!         KGP : number of points on the complete output grid(s)
!         OUTPUT : 
!         KFPRGPG  : number of output points inside the model area
!         INPUT/OUTPUT : 
!         PLA, PLO,    : latitudes, longitudes,
!         PGM,         : map factor,
!         PNORX, PNORY : compass 
!                        computed on the complete output grid(s), then only on the 
!                        points inside the model area.
!         LDPOSHOR     : true if actual interpolations

!        IMPLICIT ARGUMENTS
!        --------------------
!        See modules above

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!     ABOR1

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        Original : 98-10-01 from sufpg.F
!        R. El Khatib : 98-12-17 Replace NFPLOC for aladin to arpege
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

      LOGICAL, INTENT(IN) :: LDPOSHOR
      INTEGER, INTENT(IN) :: KGP

      REAL, INTENT(INOUT) :: PLA(KGP), PLO(KGP), PGM(KGP)
      REAL, INTENT(INOUT) :: PNORX(KGP), PNORY(KGP)

      INTEGER, INTENT(OUT) :: KFPRGPG

      LOGICAL LLFPIN(KGP)

!-----------------------------------------------------------------------
!
!     1. SELECT POINTS
!        -------------

      IF (LDPOSHOR) THEN
        IW=12
        IF (IW.EQ.4) THEN
          IROW=0
        ELSE
          IROW=1
        ENDIF
        ZXMAX=REAL(NDLUXG-NDLUNG-IROW)*EDELX
        ZYMAX=REAL(NDGUXG-NDGUNG-IROW)*EDELY
        ZXMIN=REAL(NDLUNG-1+IROW)*EDELX
        ZYMIN=REAL(NDGUNG-1+IROW)*EDELY
        KFPRGPG=0
        DO JI=1, KGP
          IF (PLA(JI).LT.ZYMIN.OR.PLA(JI).GT.ZYMAX.OR.
     &        PLO(JI).LT.ZXMIN.OR.PLO(JI).GT.ZXMAX    ) THEN
            LLFPIN(JI)=.FALSE.
          ELSE
            LLFPIN(JI)=.TRUE.
            KFPRGPG=KFPRGPG+1
          ENDIF
        ENDDO
      ELSE
        LLFPIN(:)=.TRUE.
        KFPRGPG=KGP
      ENDIF 


!     2. ARRAY TRANSFER OR ABORT
!        -----------------------

      IF (CFPFMT.EQ.'GAUSS') THEN
        IF (KFPRGPG.GT.0) THEN
!         Select points and locate them
          ALLOCATE(NFPLOC(KFPRGPG))
          IF (LALLOPR) THEN
            WRITE(NULOUT,9990) 'NFPLOC',SIZE(NFPLOC),SHAPE(NFPLOC)
          ENDIF
          IP=0
          DO JI=1, KGP
            IF (LLFPIN(JI)) THEN
              IP=IP+1
              PLA(IP)  = PLA(JI)
              PLO(IP)  = PLO(JI)
              PGM(IP)  = PGM(JI)
              PNORX(IP)= PNORX(JI)
              PNORY(IP)= PNORY(JI)
              NFPLOC(IP)=JI
            ENDIF
          ENDDO
        ELSE
          WRITE(NULOUT,*) 'NO POINTS INSIDE THE MODEL'
          CALL ABOR1('SUEFPG3 : ABOR1 CALLED')
        ENDIF
      ELSE
        IF (KFPRGPG.NE.KGP) THEN
!         There are points out of the model area
          WRITE(NULOUT,*) ' X MIN = 0., X MAX = ', ZXMAX
          WRITE(NULOUT,*) ' Y MIN = 0., Y MAX = ', ZYMAX
          INUM=1
          IERRMAX=10
          DO JI=1, KGP
            IF (.NOT.LLFPIN(JI)) THEN
              WRITE(NULOUT,*) ' INDEX, X, Y = ', JI,PLO(JI),PLA(JI)
              INUM=INUM+1
              IF (INUM.GT.IERRMAX) THEN
                WRITE(NULOUT,*) '  ETC ...'
                EXIT
              ENDIF
            ENDIF
          ENDDO
          WRITE(NULOUT,*) 'SUEFPG3 : THERE ARE POINTS OUT OF THE DOMAIN'
          WRITE(NULOUT,*) '        OR TOO NEAR OF THE DOMAIN BORDER'
          CALL ABOR1('SUEFPG3 : ABOR1 CALLED') 
        ENDIF
      ENDIF

! ---------------------------------------------------------------------
 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

      RETURN
      END SUBROUTINE SUEFPG3
