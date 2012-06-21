      SUBROUTINE RELNEW(LDITM,KPDG,PZR,PZM)


      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NDGUN    ,NDGUX    ,NDLUN    ,NDLUX    ,NFLEV    ,
     &            NSMAX    ,NSEFRE   ,NSPEC2
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NQUAD    ,LRPOLE   ,LELAM
      USE YOMCST   , ONLY : RG
      USE YOMGEM   , ONLY : NLOEN    ,NMEN     ,NSTAGP   ,VALH     ,
     &            VBH      ,NSTTYP   ,NHTYP    ,RMUCEN   ,RLOCEN   ,
     &            RSTRET   ,VP00
      USE YOMLEG   , ONLY : RMU
      USE YOMLAP   , ONLY : NSPINDX
      USE PTRSPOR  , ONLY : XRNM     ,XREV

#ifdef DOC
!**** *RELNEW*

!     PURPOSE.
!     --------

!     Reads a new orography ,checks the *CADRE* , and makes a spectral
!     truncation. May also read a new land-sea mask, according to LDITM.

!**   INTERFACE.
!     ----------

!     CALL RELNEW(LDITM,KPDG,PZR,PZM)
!         LDITM : Option for reading a new land-sea mask
!         KPDG  : Size of the field
!         PZR   : Orography
!         PZM   : Land-sea mask

!     METHOD.
!     -------

!     The fields are read on unit 'Neworog'.
!     The grid point values are returned in PZR and PZM.
!     For ARPEGE, the spectral coefficients for orography are stored in XRNM.

!     EXTERNALS.
!     ----------

!     FAITOU , FACILE , FAIRME
!     CHIEN  , CCHIEN 
!     REESPESM , SPEREESM

!     AUTHORS.
!     --------

!         M. DEQUE  92-02-15

!     MODIFICATIONS.
!     --------------
!     Modified by R. EL Khatib : 94-03-08 comdeck PTRSPOR
!     Modified by L.Isaksen    : 95-06-06 Reordering of spectral arrays
!     Modified by M.Hamrud     : 95-12-22 Change of XREV,XPDS layout
!     Modified by D.Giard      : 97-03-13 Options LDITM and LELAM 

#endif
      IMPLICIT LOGICAL(L)

      REAL PZR(KPDG),PZM(KPDG)
      REAL ZXSNM(NSPEC2),ZW(NDLON*NDGL)
      CHARACTER*16 CLNOMC

      IREP=0
      IARI=0
      INUM=7
      IMES=1
      IARP=2
      CLNOMC='Cadre.orog      '
      ZEPS=1.E-6

      LLPOLE=.FALSE.
      IXF= 1
      INC= 1
      ISH= 1

!     1. OPEN THE FILE AND CHECKS GEOMETRY.
!        ----------------------------------

      CALL FAITOU(IREP,INUM,.TRUE.,'Neworog','OLD',.TRUE.,.TRUE.,IMES,
     &            IARP,IARI,CLNOMC)

      IF (LELAM) THEN
! ALADIN
        IINF=-2
        CALL CCHIEN(CLNOMC,INUM,IINF)

        IXF = NDLUX-NDLUN+1
        INC = NDLON
        ISH = NDLUN-1
        IF (IINF.EQ.-3) THEN
          INC = IXF
          ISH = 0
        ENDIF
      ELSE
! ARPEGE
        IINF=-1
        CALL CHIEN(CLNOMC,NSTTYP,RMUCEN,RLOCEN,RSTRET,NSMAX,NDGL,NDLON,
     &             NLOEN,NMEN,RMU,NHTYP,NFLEV,VP00,VALH,VBH,
     &             LRPOLE,NQUAD,IINF,NDGSA,NDGEN,ZEPS,LLPOLE,NULOUT)
      ENDIF

!     2. READS AND TRANSFORMS OROGRAPHY.
!        -------------------------------

      IF (LELAM) THEN
! ALADIN
        CALL FACILE(IREP,INUM,'SURF',1,'GEOPOTENTIEL',ZW,.FALSE.)

        INDEX1 = 0
        INDEX2 = 0
        DO JY=NDGUN,NDGUX
          DO JX=1,IXF
            PZR(JX+INDEX1) = ZW(JX+ISH+INDEX2)/RG
          ENDDO
          INDEX1 = INDEX1 + IXF
          INDEX2 = INDEX2 + INC
        ENDDO
      ELSE
! ARPEGE
        CALL FACILE(IREP,INUM,'SURF',1,'GEOPOTENTIEL',PZR,.FALSE.)

        INDIK=0
        IF(LLPOLE) INDIK=NLOEN(1)
        DO JJ=1,NDGL
          DO J=1,NLOEN(JJ)
            INDIK=INDIK+1
            XREV(J+NSTAGP(JJ))=PZR(INDIK)/RG
          ENDDO
        ENDDO
        CALL REESPESM(1,1,ZXSNM,XREV)
        DO JS=1,NSEFRE
          XRNM(JS)=ZXSNM(NSPINDX(JS))
        ENDDO
        CALL SPEREESM(1,1,ZXSNM,XREV,.FALSE.)
        INDIK=0
        DO JJ=1,NDGL
          DO J=1,NLOEN(JJ)
            INDIK=INDIK+1
            PZR(INDIK)=XREV(J+NSTAGP(JJ))
          ENDDO
        ENDDO
      ENDIF

!     3. READS LAND-SEA MASK.
!        --------------------

      IF (LDITM) THEN

        IF (LELAM) THEN
! ALADIN
          CALL FACILE(IREP,INUM,'SURF',1,'IND.TERREMER',ZW,.FALSE.)

          INDEX1 = 0
          INDEX2 = 0
          DO JY=NDGUN,NDGUX
            DO JX=1,IXF
              PZM(JX+INDEX1) = ZW(JX+ISH+INDEX2)
            ENDDO
            INDEX1 = INDEX1 + IXF
            INDEX2 = INDEX2 + INC
          ENDDO
        ELSE
! ARPEGE
          CALL FACILE(IREP,INUM,'SURF',1,'IND.TERREMER',PZM,.FALSE.)
        ENDIF

      ENDIF

      CALL FAIRME(IREP,INUM,'KEEP')
      RETURN
      END SUBROUTINE RELNEW
