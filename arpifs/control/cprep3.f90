      SUBROUTINE CPREP3

      USE PARDIM   , ONLY : JPMXLE   ,JPMXGL
      USE YOMLUN   , ONLY : NULOUT   ,NINISH   ,NINIGG
      USE YOMCT0   , ONLY : NQUAD    ,LMESSP
      USE YOMDIM   , ONLY : NDGLG    ,NDLON    ,NSEFRE   ,NSPEC2   ,
     &            NSMAX    ,NFLEVG   ,NDGSAG   ,NDGENG 
      USE YOMGEM   , ONLY : NLOENG   ,NSTAGP   ,NHTYP    ,NBDYSZ   ,
     &            NSTTYP   ,RMUCEN   ,RLOCEN   ,RSTRET   ,
     &            VP00     ,VALH     ,VBH
      USE YOMOP    , ONLY : CFNISH   ,CFNIGG   ,CNMCA
      USE YOMDIF   , ONLY : JPMAXFI  ,CFIELD   ,CXREF    ,NNIVO    ,
     &            LWIND

#ifdef DOC

!**** *CPREP3*  - extract some fields

!     Purpose.
!     --------
!     extract fields and compute wind

!**   Interface.
!     ----------
!        *CALL* *CPREP3

!        Explicit arguments :     NONE
!        --------------------


!        Implicit arguments :      One name of field
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        CHIEN
!        Some FA routines: FAITOU,FADIES,FACIES,FANDAR,FACILE,FAIENC,FAIRME
!        Some LFI routines: LFIMST,LFILAF
!        SPREORD,SPEREESM


!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!        Note de travail ARPEGE NR 17

!     Author.
!     -------
!        Yves Bouteloup  *DMN*

!     Modifications.
!     --------------
!        Original : 91-04-13
!        (Y.Bouteloup 92-04-15) : Vertical compatibility for input file
!             (Poles or not in input file use of reduce grid)
!        12/05/92: K. YESSAD (METEO-FRANCE CNRM/GMAP): cleaning, doctorization.
!        16/11/92: R. EL KHATIB : common yomdif
!        04/03/93: R. EL KHATIB : use of reduced grid.
!        26/07/94: F. BOUTTIER : correct wind business and cleanup.
!        06/06/95: L. ISAKSEN :  reordering of spectral arrays
!        95-12-22: M.Hamrud   : Change of ZREEL layout
!        98-03-17: R. EL KHATIB : SPREORD
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option + cleanings.
!         - removal of LRPOLE in YOMCT0.
!         - removal of argument .FALSE. in 'CALL SPEREESM'.
!         - removal of argument LLPOL in 'CALL SPEUVSM'.
!         - use CHIEN to compare the frame to the namelist variables.
!         - bugs corrections, major cleaning.
!         - correction of false comments.
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

!     LOCAL CHARACTER:
      CHARACTER*16 CLEXP,CLEXPU,CLEXPV,CLKHI,CLPSI,CLPKHI,CLPPSI
      CHARACTER*16 CLLEC

!     LOCAL INTEGER:
      INTEGER IDATEF(11),IPSI,IKHI
      INTEGER INLOPA(JPMXGL/2),INOZPA(JPMXGL/2)

!     LOCAL LOGICAL:
      LOGICAL LLVENT,LLKHI,LLPSI,LLHTYP,LLFICP

!     LOCAL REAL:
      REAL ZREXP(NDLON,NDGLG)
!     * Remark: the actual useful dimension for array ZLECE
!       may be lower than NDLON*(NDGLG+2) according to the values of LLFICP,
!       IHTYP and NHTYP.
      REAL ZLECE(NDLON*(NDGLG+2))
      REAL ZSINLA(JPMXGL/2),ZAHYBR(JPMXLE),ZBHYBR(JPMXLE)
      REAL ZSEXPI(NSEFRE)
      REAL ZSEXP(NSPEC2)
      REAL ZKHI(1,NSPEC2),ZPSI(1,NSPEC2)
      REAL ZREEL(NBDYSZ),ZSPEC(1,NSPEC2)
      REAL ZU(NBDYSZ),ZV(NBDYSZ)
      REAL ZGEMU(NDGSAG:NDGENG)

!     ------------------------------------------------------------------

!*       1.    START OF ROUTINE.
!              -----------------

!*       1.1   INITIALISATIONS

      WRITE(NULOUT,*)
      WRITE(NULOUT,*) ' ENTRANCE IN CPREP3   !!!!!!! '
      WRITE(NULOUT,*)
      IF (LMESSP) THEN
        WRITE(NULOUT,*) ' DM CODE NOT AVAILABLE FOR CPREP3.'
        CALL ABOR1('CPREP3: ABOR1 CALLED')
      ENDIF

      IPSI=-1
      IKHI=-1
      CLLEC='CADRE LECTURE'
      CLPSI='FONC.COURANT    '
      CLKHI='POT.VITESSE     '
      CLPPSI='            '
      CLPKHI='            '
      LLKHI=.FALSE.
      LLPSI=.FALSE.
      LLVENT=.FALSE.
      IREP=0
      ZEPS2=1.E-10

!*      1.2   OPEN INPUT FILE.

      INIMES=1
      INBARP=0
      INBARI=0
      CALL FAITOU(IREP,NINISH,.TRUE.,CFNISH,'OLD',.TRUE.,
     &              .TRUE.,INIMES,INBARP,INBARI,CLLEC)
      CALL LFIMST(IREP,NINISH,.FALSE.)
      CALL LFILAF(IREP,NINISH,.FALSE.)
      CALL FADIES(IREP,NINISH,IDATEF)

!     * First reading of the file frame to get IHTYP and ZSINLA.
      CALL FACIES(CLLEC,ITYPTR,ZSLAPO,ZCLOPO,ZSLOPO,ZCODIL,ITRONC,
     & INLATI,INXLON,INLOPA,INOZPA,ZSINLA,INIVER,ZREFER,ZAHYBR,
     & ZBHYBR,.FALSE.)

      IF (INLOPA(1).NE.INXLON) THEN
        IF(INLOPA(1).EQ.16) THEN
          IHTYP = 1
          WRITE(NULOUT,*) 'FILE HAS REDUCED GRID '
        ELSE
          IHTYP = 2
          WRITE(NULOUT,*) 'FILE HAS REDUCED GRID - ECMWF'
        ENDIF
      ELSE
        WRITE(NULOUT,FMT='(A)') ' FILE HAS COMPLETE GRID '
        IHTYP = 0
      ENDIF
      IF (ZSINLA(1).GT.1.-ZEPS2) THEN
        WRITE(NULOUT,FMT='(A)') ' FILE CONTAINS POLES '
        IPLUS=1
        ILENE=INLOPA(1)
      ELSE
        WRITE(NULOUT,FMT='(A)') ' FILE DOES NOT CONTAIN POLES '
        IPLUS=0
        ILENE=0
      ENDIF
      IST=ILENE+1

!     * CHIEN does a second call to FACIES, but we do not want to
!       compare (NHTYP,NLOENG,NMENG) with (IHTYP,INLOPA,INOZPA)
!       in this call to CHIEN.
      CALL CHIEN(CLLEC,NSTTYP,RMUCEN,RLOCEN,RSTRET,NSMAX,
     & NDGLG,NDLON,INLOPA(1+IPLUS),INOZPA(1+IPLUS),ZGEMU,IHTYP,
     & NFLEVG,VP00,VALH,VBH,
     & NQUAD,0,NDGSAG,NDGENG,ZEPS2,LLFICP,NULOUT)

      WRITE(NULOUT,FMT='(A)')
     & ' NAMELIST DATA ARE CONSISTENT WITH FILE FRAME ONES.'
      WRITE(NULOUT,*)

!*      1.3   COMPARISON OF IHTYP AND NHTYP.
!             IHTYP has not been compared to NHTYP in CHIEN.
!             We want to accept the following constraints.
!             - IHTYP can be equal to NHTYP.
!             - If NHTYP=0, IHTYP can be > 0.

      INOCOH=0
!     * Are IHTYP and NHTYP consistent?
      LLHTYP=.NOT.((NHTYP.EQ.IHTYP).OR.(NHTYP.EQ.0))
      IF (LLHTYP) THEN
        INOCOH=INOCOH+1
        WRITE(NULOUT,FMT='(A)')
     &   ' - Inconsistent values of IHTYP and NHTYP.'
        WRITE(NULOUT,FMT='(A)')
     &   '   Relaunch with NHTYP=0 or NHTYP=IHTYP.'
      ENDIF

      WRITE(NULOUT,*)
      IF (INOCOH.GT.0) THEN
        CALL ABOR1('CPREP3: ABOR1 CALLED')
      ENDIF

!*      1.4   OPEN RETURN FILE.

      INBARP=3
      CALL FAITOU(IREP,NINIGG,.TRUE.,CFNIGG,'UNKNOWN',.TRUE.,
     &              .TRUE.,INIMES,INBARP,INBARI,CNMCA)
      CALL LFIMST(IREP,NINIGG,.FALSE.)
      CALL FANDAR(IREP,NINIGG,IDATEF)

!     ------------------------------------------------------------------

!*       2.    MAIN LOOP OF ROUTINE.
!              ---------------------

      DO JM=1,JPMAXFI

!*      2.1  CASE NNIVO=-1 : EXIT THE LOOP

        IF (NNIVO(JM).EQ.-1) EXIT

!*      2.2  CASE NNIVO > 0 :
!            READ SPECTRAL FIELDS.

        IF (NNIVO(JM).GT.0) THEN

!*        2.2.1  READ THE SPECTRAL FIELDS.

          CALL FACILE(IREP,NINISH,CXREF(JM)
     &     ,NNIVO(JM),CFIELD(JM),ZSEXPI,.TRUE.)
          CALL SPREORD(1,ZSEXPI,ZSEXP,.TRUE.)

!         2.2.2  MAIN WIND TESTING.

          WRITE(NULOUT,*) 'JM=',JM,' CFIELD=',CFIELD(JM)
          IF (LWIND.AND.(CFIELD(JM)(1:10).EQ.CLKHI(1:10))) THEN
            WRITE(NULOUT,*) ' LLKHI IS SET'
            LLKHI=.TRUE.
            DO JSE=1,NSPEC2
              ZKHI(1,JSE)=ZSEXP(JSE)
            ENDDO
            IKHI=NNIVO(JM)
            CLPKHI=CXREF(JM)
          ELSEIF (LWIND.AND.(CFIELD(JM)(1:10).EQ.CLPSI(1:10))) THEN
            WRITE(NULOUT,*) ' LLPSI IS SET'
            LLPSI=.TRUE.
            DO JSE=1,NSPEC2
              ZPSI(1,JSE)=ZSEXP(JSE)
            ENDDO
            IPSI=NNIVO(JM)
            CLPPSI=CXREF(JM)
          ENDIF

!*        2.2.3   RETURN IN GRID POINT SPACE OR COMPUTE WIND.

          LLVENT
     &     =LLKHI.AND.LLPSI.AND.(IPSI.EQ.IKHI).AND.(CLPPSI.EQ.CLPKHI)

          IF (.NOT.(LLKHI.OR.LLPSI)) THEN
            WRITE(NULOUT,*) 'WRITING A NON-WIND FIELD:',CFIELD(JM)
            CLEXP=CFIELD(JM)
            DO JSE=1,NSPEC2
              ZSPEC(1,JSE)=ZSEXP(JSE)
            ENDDO
            CALL SPEREESM(1,1,ZSPEC,ZREEL)
            INDEX=0
            DO JGL=1,NDGLG
              DO JLON=1,NLOENG(JGL)
                ZLECE(INDEX+JLON)=ZREEL(JLON+NSTAGP(JGL))
              ENDDO
              INDEX=INDEX+NLOENG(JGL)
            ENDDO
            CALL FAIENC(IREP,NINIGG,CXREF(JM),NNIVO(JM),CLEXP
     &       ,ZLECE,.FALSE.)
          ELSEIF (LLVENT) THEN
            WRITE(NULOUT,*) 'COMPUTING AND WRITING WIND COMPONENTS'
            CALL SPEUVSM(ZPSI,ZKHI,ZU,ZV,1,1,2)
            INDEX=0
            DO JGL=1,NDGLG
              DO JLON=1,NLOENG(JGL)
                ZLECE(INDEX+JLON)=ZU(JLON+NSTAGP(JGL))
              ENDDO
              INDEX=INDEX+NLOENG(JGL)
            ENDDO
            CLEXPU='U_COMPONENT'
            CALL FAIENC(IREP,NINIGG,CLPKHI,IKHI,CLEXPU,ZLECE
     &       ,.FALSE.)
            INDEX=0
            DO JGL=1,NDGLG
              DO JLON=1,NLOENG(JGL)
                ZLECE(INDEX+JLON)=ZV(JLON+NSTAGP(JGL))
              ENDDO
              INDEX=INDEX+NLOENG(JGL)
            ENDDO
            CLEXPV='V_COMPONENT'
            CALL FAIENC(IREP,NINIGG,CLPPSI,IPSI,CLEXPV,ZLECE
     &       ,.FALSE.)
            LLKHI=.FALSE.
            LLPSI=.FALSE.
            LLVENT=.FALSE.
            IPSI=-1
            IKHI=-1
            CLPPSI='            '
            CLPKHI='            '
          ENDIF

        ENDIF

!*      2.3  CASE NNIVO = 0 :
!            READ GRID POINT FIELDS.

        IF (NNIVO(JM).EQ.0) THEN

!*        2.3.1  READ THE GRID POINT FIELDS.

          WRITE(NULOUT,*) 'WRITING A GRID-POINT FIELD:',CFIELD(JM)
          CALL FACILE(IREP,NINISH,CXREF(JM),1,CFIELD(JM),ZLECE
     &     ,.FALSE.)

!*        2.3.2  WRITE OUTPUT FIELDS.

          CLEXP=CFIELD(JM)

          IF (NHTYP.EQ.IHTYP) THEN

            CALL FAIENC(IREP,NINIGG,CXREF(JM),1,CLEXP,ZLECE(IST)
     &       ,.FALSE.)

          ELSEIF ((NHTYP.EQ.0).AND.(NHTYP.NE.IHTYP)) THEN

            ILEN=0
            DO JGL=1,NDGLG
              IGL=JGL+IPLUS
              IF (JGL.GT.NDGLG/2) IGL=NDGLG-JGL+1+IPLUS
              DO JLON=1,NDLON
                ILON=NINT( 1.+REAL(JLON-1)*REAL(INLOPA(IGL))/
     &           REAL(NDLON))
                ILON=1+MOD(ILON-1,INLOPA(IGL))
                ZREXP(JLON,JGL)=ZLECE(ILON+ILEN+ILENE)
              ENDDO
              ILEN=ILEN+INLOPA(IGL)
            ENDDO
            CALL FAIENC(IREP,NINIGG,CXREF(JM),1,CLEXP,ZREXP(1,1)
     &       ,.FALSE.)
          ENDIF

        ENDIF

      ENDDO

!     ------------------------------------------------------------------

!*       3.    CLOSE FILES.
!              ------------

      CALL LFILAF(IREP,NINIGG,.FALSE.)
      CALL FAIRME(IREP,NINISH,'UNKNOWN')
      CALL FAIRME(IREP,NINIGG,'UNKNOWN')

      RETURN
      END SUBROUTINE CPREP3
