      SUBROUTINE PROENSUITE(NSTYP,PSLAPO,PLOCEN,                        &
     &   RSTRET,NSMAX,NDGL,NDLON,KNLOPA,PSINLA,                         &
     &   NHTYP,NFLEVG,VAH,VBH,KDGSA,KDGEN,                              &
     &   KSEC2PL,KSEC2ML,KSEC2GG,KSEC3,KSEC4,PSEC2,PSEC3)
!
!       BUT:
!       -----
!       DEFINITION DE L'ENTETE GRIB DU CHAMP
!
!       METHODE.
!       ---------
!
!        REFERENCE.
!       -----------
!                   SUGRIB.F dans cy18t3/setup
!
!        AUTEUR.
!        --------
!
!        Jean-Marc AUDOIN  CNRM/GMAP/EXT     5/8/98
!
!        MODIFICATIONS.
!        --------------
!
!-------------------------------------------------------------------
!
        USE PARKIND1  ,ONLY : JPIM     ,JPRB
!
        IMPLICIT NONE
!

        INTEGER(KIND=JPIM) :: NSTYP
        INTEGER(KIND=JPIM) :: NHTYP
        REAL(KIND=JPRB) :: PSLAPO
        REAL(KIND=JPRB) :: PLOCEN
        REAL(KIND=JPRB) :: RSTRET
        INTEGER(KIND=JPIM) :: NSMAX
        INTEGER(KIND=JPIM) :: NDGL
        INTEGER(KIND=JPIM) :: NDLON
        INTEGER(KIND=JPIM) :: KDGSA
        INTEGER(KIND=JPIM) :: KDGEN
        INTEGER(KIND=JPIM),DIMENSION(KDGSA:KDGEN) :: KNLOPA
!       INTEGER,DIMENSION(KDGSA:KDGEN) :: INOZPA
        REAL(KIND=JPRB),DIMENSION(KDGSA:KDGEN) :: PSINLA
        INTEGER(KIND=JPIM) :: NFLEVG
!       REAL                           :: ZREFER
        REAL(KIND=JPRB),DIMENSION(0:NFLEVG) :: VAH
        REAL(KIND=JPRB),DIMENSION(0:NFLEVG) :: VBH
!
        INTEGER(KIND=JPIM),DIMENSION(22) :: KSEC2PL
        INTEGER(KIND=JPIM),DIMENSION(22) :: KSEC2ML
        INTEGER(KIND=JPIM),DIMENSION(22+NDGL) :: KSEC2GG
        REAL(KIND=JPRB),DIMENSION(10+2*(NFLEVG+1)) :: PSEC2
!               real parameter for GRIB section 2
        INTEGER(KIND=JPIM),DIMENSION(2) ::  KSEC3
!               parameter for grib section 3 bip map section
!               en fait cela ne sert a rien ecrasement dans gribex
!
        REAL(KIND=JPRB),DIMENSION(2)    :: PSEC3
!               real parameter for GRIB section 3 missing data value
!
        INTEGER(KIND=JPIM),DIMENSION(42) ::  KSEC4
!
        REAL(KIND=JPRB) :: ZPI

        REAL(KIND=JPRB) :: RLATIG1
        REAL(KIND=JPRB) :: RLATIGNDGL
!
        INTEGER(KIND=JPIM) :: J
!
              ZPI=2.0_JPRB*ASIN(1.0_JPRB)
!  parameter for GRIB code section 2, section de description de la grille
!               ici ce sera une lat/lon
!
!       1.2   INTEGER BLOCK 2, SPECTRAL REPRESENTATION,PRESSURE LEVELS

        IF(NSTYP.GE.2) THEN
        KSEC2PL(1)=80
        ELSEIF(ABS(RSTRET-1.0_JPRB).GE.1.E-10_JPRB) THEN
        KSEC2PL(1)=70
        ELSE
        KSEC2PL(1)=50
        ENDIF
        KSEC2PL(2)=NSMAX
        KSEC2PL(3)=NSMAX
        KSEC2PL(4)=NSMAX
        KSEC2PL(5)=1
        KSEC2PL(6)=1
!    attention dans sugrib     KSEC2PL(6)=2
        DO J=7,11
        KSEC2PL(J)=0
        ENDDO
        KSEC2PL(12)=0
        KSEC2PL(13)=0
        KSEC2PL(14)=0
        IF(NSTYP.GE.2) THEN
        KSEC2PL(15)=180.0_JPRB/ZPI*1000.0_JPRB*ASIN(PSLAPO)
        KSEC2PL(16)=180.0_JPRB/ZPI*1000.0_JPRB*PLOCEN
        ELSE
        KSEC2PL(15)=0
        KSEC2PL(16)=0
        ENDIF
        DO J=17,22
        KSEC2PL(J)=0
        ENDDO
!
!*       1.3   INTEGER BLOCK 2, SPECTRAL REPRESENTATION,MODEL LEVELS.
        IF(NSTYP.GE.2) THEN
        KSEC2ML(1)=80
        ELSEIF(ABS(RSTRET-1.0_JPRB).GE.1.E-10_JPRB) THEN
        KSEC2ML(1)=70
        ELSE
        KSEC2ML(1)=50
        ENDIF
        KSEC2ML(2)=NSMAX
        KSEC2ML(3)=NSMAX
        KSEC2ML(4)=NSMAX
        KSEC2ML(5)=1
        KSEC2ML(6)=1
!    meme remarque
        DO J=7,11
        KSEC2ML(J)=0
        ENDDO
        KSEC2ML(12)=2*(NFLEVG+1)
        KSEC2ML(13)=0
        KSEC2ML(14)=0
        IF(NSTYP.GE.2) THEN
        KSEC2ML(15)=180.0_JPRB/ZPI*1000.0_JPRB*ASIN(PSLAPO)
        KSEC2ML(16)=180.0_JPRB/ZPI*1000.0_JPRB*PLOCEN
        ELSE
        KSEC2ML(15)=0
        KSEC2ML(16)=0
        ENDIF
        DO J=17,22
        KSEC2ML(J)=0
        ENDDO
!
!*       1.4   INTEGER BLOCK 2, GAUSSIAN GRID REPRESENTATION.
!
        IF(NSTYP.GE.2) THEN
        KSEC2GG(1)=34
        ELSEIF(ABS(RSTRET-1.0_JPRB).GE.1.E-10_JPRB) THEN
        KSEC2GG(1)=24
        ELSE
        KSEC2GG(1)=4
        ENDIF
!
        KSEC2GG(2)=NDLON
        KSEC2GG(3)=NDGL
!
        RLATIG1=ASIN(MAX(-1.0_JPRB,MIN(1.0_JPRB,PSINLA(1))))
!
        KSEC2GG(4)=180.0_JPRB/ZPI*1000.0_JPRB*RLATIG1
        KSEC2GG(5)=0
        KSEC2GG(6)=0
!
        RLATIGNDGL=ASIN(MAX(-1.0_JPRB,MIN(1.0_JPRB,-PSINLA(1))))
        KSEC2GG(7)=180.0_JPRB/ZPI*1000.0_JPRB*RLATIGNDGL
        KSEC2GG(8)=(360*1000*NDLON)/(NDLON+1)
        KSEC2GG(9)=360*1000/(NDLON+1)
!
        KSEC2GG(10)=(NDGL+1)/2
        KSEC2GG(11)=0
        KSEC2GG(12)=0
        KSEC2GG(13)=0
        KSEC2GG(14)=0
        IF(NSTYP.GE.2) THEN
          KSEC2GG(15)=180.0_JPRB/ZPI*1000.0_JPRB*ASIN(PSLAPO)
          KSEC2GG(16)=180.0_JPRB/ZPI*1000.0_JPRB*PLOCEN
        ELSE
          KSEC2GG(15)=0
          KSEC2GG(16)=0
        ENDIF
        KSEC2GG(17)=MIN(NHTYP,1)
        KSEC2GG(18)=0
        KSEC2GG(19)=0
        KSEC2GG(20)=0
        KSEC2GG(21)=0
        KSEC2GG(22)=0
        DO J=1,NDGL
          KSEC2GG(22+J)=KNLOPA(J)
        ENDDO
!
!*       1.5   INTEGER BLOCK 3
!
        KSEC3(1)=0
        KSEC3(2)=0
!
!*       1.6   INTEGER BLOCK 4
!
        DO J=1,42
         KSEC4(J)=0
        ENDDO
!
!*       1.7   REAL BLOCK 2
!
        PSEC2(1)=0.0_JPRB
        PSEC2(2)=RSTRET
        DO J=3,10
          PSEC2(J)=0.0_JPRB
        ENDDO
!
        DO J=0,NFLEVG
          PSEC2(J+11)=VAH(J)
          PSEC2(J+11+NFLEVG+1)=VBH(J)
        ENDDO
!
!*       1.8   REAL BLOCK 3
!
        PSEC3(1)=0.0_JPRB
        PSEC3(2)=0.0_JPRB
!
        RETURN
        ENDSUBROUTINE PROENSUITE
