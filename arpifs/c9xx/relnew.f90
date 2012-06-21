      SUBROUTINE RELNEW(LDITM,LDFIT,KPDG,PZR,PZM)


      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NDGUN    ,NDGUX    ,NDLUN    ,NDLUX    ,NFLEV    ,
     &            NSMAX    ,NSEFRE   ,NSPEC2
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NQUAD    ,LELAM
      USE YOMCST   , ONLY : RG
      USE YOMGEM   , ONLY : NLOEN    ,NMEN     ,NSTAGP   ,VALH     ,
     &            VBH      ,NBDYSZ   ,NSTTYP   ,NHTYP    ,RMUCEN   ,
     &            RLOCEN   ,RSTRET   ,VP00     ,NGPTOTG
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
!         LDFIT : Option for making spectral fit of orography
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
!     LFINFO

!     AUTHORS.
!     --------

!         M. DEQUE  92-02-15

!     MODIFICATIONS.
!     --------------
!     Modified by R. EL Khatib : 94-03-08 comdeck PTRSPOR
!     Modified by L.Isaksen    : 95-06-06 Reordering of spectral arrays
!     Modified by M.Hamrud     : 95-12-22 Change of XREV,XPDS layout
!     Modified by D.Giard      : 97-03-13 Options LDITM and LELAM 
!     Modified by P.Le Moigne  : 98-05-26 Read spectral orog. if pdg orog.
!                                         doesn't exist in input file.
!     Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!      - LRPOLE removed from YOMCT0, 'CALL CHIEN', 'CALL SPEREESM'.
!      - LLPOLE renamed into LLFICP.
!      - for spherical geometry, check that the output arrays PZM and PZR have
!        no polar values and have their non polar values in elements
!        1 to NGPTOTG.

#endif
      IMPLICIT LOGICAL(L)

      REAL PZR(KPDG),PZM(KPDG)
      REAL ZXSNM(NSPEC2),ZW(NBDYSZ)
      REAL ZSPEC(NSPEC2)
      CHARACTER*16 CLNOMC

      IREP=0
      IARI=0
      INUM=7
      IMES=1
      IARP=2
      CLNOMC='Cadre.orog      '
      ZEPS=1.E-6

      LLFICP=.FALSE.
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
     &             NQUAD,IINF,NDGSA,NDGEN,ZEPS,LLFICP,NULOUT)
      ENDIF

!     2. READS AND TRANSFORMS OROGRAPHY.
!        -------------------------------

      IF (LELAM) THEN
! ALADIN
        CALL LFINFO(IREP,INUM,'SURFGEOPOTENTIEL',ILONG,IPOSEX)
        LLNOTF=IREP.EQ.0.AND.ILONG.EQ.0.AND.IPOSEX.EQ.0
        IF (LLNOTF) THEN
          CALL LFINFO(IREPS,INUM,'SPECSURFGEOPOTEN',ILONGS,IPOSEXS)
          LLNOTFS=IREPS.EQ.0.AND.ILONGS.EQ.0.AND.IPOSEXS.EQ.0
          IF (LLNOTFS) THEN
            CALL ABOR1('RELNEW: NO OROGRAPHY AVAILABLE ')
          ELSE
            LDFIT=.FALSE.
            CALL FACILE(IREP,INUM,'SPECSURF',1,'GEOPOTENTIEL',
     &                  ZSPEC,.TRUE.)
            DO J=1,NSEFRE
              ZXSNM(NSPINDX(J))=ZSPEC(J)
              XRNM(J)=ZXSNM(NSPINDX(J))/RG
            ENDDO
            CALL ESPEREESM(1,1,ZXSNM,ZW)
            INDEX1 = 0
            INDEX2 = 0
            DO JY=NDGUN,NDGUX
              DO JX=1,IXF
                PZR(JX+INDEX1) = ZW(JX+1+ISH+INDEX2)/RG
              ENDDO
              INDEX1 = INDEX1 + IXF
              INDEX2 = INDEX2 + INC + 3
            ENDDO
            DO JY=1,NDGL
              DO JX=1,NDLON
                XREV(JX+NSTAGP(JY))=ZW(JX+NSTAGP(JY))/RG
              ENDDO
            ENDDO
          ENDIF
        ELSE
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
        ENDIF 
      ELSE
! ARPEGE
        CALL LFINFO(IREP,INUM,'SURFGEOPOTENTIEL',ILONG,IPOSEX)
        LLNOTF=IREP.EQ.0.AND.ILONG.EQ.0.AND.IPOSEX.EQ.0
        IF (LLNOTF) THEN
          CALL LFINFO(IREPS,INUM,'SPECSURFGEOPOTEN',ILONGS,IPOSEXS)
          LLNOTFS=IREPS.EQ.0.AND.ILONGS.EQ.0.AND.IPOSEXS.EQ.0
          IF (LLNOTFS) THEN
            CALL ABOR1('RELNEW: NO OROGRAPHY AVAILABLE ')
          ELSE
            CALL FACILE(IREP,INUM,'SPECSURF',1,'GEOPOTENTIEL',
     &                  ZSPEC,.TRUE.)
            CALL SPREORD(1,ZSPEC,ZXSNM,.TRUE.)
            DO JS=1,NSEFRE
              ZXSNM(NSPINDX(JS))=ZXSNM(NSPINDX(JS))/RG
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
        ELSE
          CALL FACILE(IREP,INUM,'SURF',1,'GEOPOTENTIEL',PZR,.FALSE.)

          INDIK=0
          IF(LLFICP) INDIK=NLOEN(1)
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
          IF (LLFICP) THEN
!           * use of ZW as work array to write a vectorisable memory transfer.
!             The number of transferred values is NGPTOTG, so ZW is correctly
!             (over)dimensioned. Polar values have to be removed from PZM,
!             and non polar values written from the first element of PZM.
            ZW(1:NGPTOTG)=PZM(NLOEN(1)+1:NLOEN(1)+NGPTOTG)
            PZM(1:NGPTOTG)=ZW(1:NGPTOTG)
          ENDIF
        ENDIF

      ENDIF

      CALL FAIRME(IREP,INUM,'KEEP')
      RETURN
      END SUBROUTINE RELNEW
