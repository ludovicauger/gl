      SUBROUTINE SUGRCLIASM(KDEB2,KFIN,KGP,KFIRST,PFIELD)


      USE YOMLUN   , ONLY : NULOUT   ,NULCL1   ,NULCL2   ,NINISH
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NFLEV    ,NFLEVG   ,NSMAX
      USE YOMCST   , ONLY : RDAY
      USE YOMDPHY  , ONLY : NVCLIX
      USE YOMGEM   , ONLY : NLOEN    ,NMEN     ,NSTAGP   ,VALH     ,
     &            VBH      ,NSTTYP   ,NHTYP    ,NBDYSZ   ,RMUCEN   ,
     &            RLOCEN   ,RSTRET   ,VP00
      USE YOMCT0   , ONLY : CNMEXP   ,NQUAD    ,LCANARI  ,LELAM
      USE YOMRIP   , ONLY : NINDAT
      USE YOMCT1   , ONLY : LRFILAF
      USE YOMPHYDS , ONLY : CVCLIX   ,NFLDPTP
      USE YOMMCC   , ONLY : LMCC01
      USE QACLIM   , ONLY : LCLIM
      USE YOMFPC   , ONLY : LFPMOIS

#ifdef DOC

!**** *SUGRCLIASM*  - Initialize the clim. gridpoint fields from *FA*

!     Purpose.
!     --------
!           Initialize the clim. gridpoint fields from *FA*

!**   Interface.
!     ----------
!        *CALL* *SUGRCLIASM(...)*

!        Explicit arguments : KDEB2 - first latitude to be read from filee
!        ------------------   KFIN  - last latitude to be read from file
!                             KGP   - dimension for PFIELD
!                             KFIRST- first field to be filled in PFIELD
!                             PFIELD- array for fields

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.     FA* and LFI* subroutines
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17

!     Author.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*
!        F. Taillefer   *METEO-FRANCE*

!     Modifications.
!     --------------
!        ORIGINAL : 94-04-08 from SUGRIDA
!        Modified : R. El Khatib 95-09-12 (LELAM case)
!        Modified : B. Urban 97-02-20 (merging with CALCLI)
!        Modified : R. El Khatib 97-12-02 (move CANARI to SUCACLIASM)
!        Modified : R. El Khatib 98-02-26 LFPMOIS
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!         - removal of LRPOLE in YOMCT0 and in 'CALL CHIEN'.
!         - removal of LLPOLE and code under LRPOLE, LLPOLE.
!         - one can read ARPEGE files with or without poles, but polar
!           values are never copied in array PFIELD from
!           now on. ZREAL can contain polar values or not according to LLFICP.
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)




!     * Remark: the actual useful dimension of ZREAL is
!       NLOENG(1)+NGPTOTG+NLOENG(NDGL) if ARPEGE file contains poles.
!       NGPTOTG if ARPEGE file does not contain poles.
      REAL ZREAL(NDLON*(NDGL+2))
      REAL PFIELD(NBDYSZ,KGP)
      REAL ZGEMU(NDGSA:NDGEN)
      INTEGER IDATEF(11), IDATES(11)
      CHARACTER*16 CLIDEN,CLLEC,CLLEC2
      CHARACTER*200 CLFN
      CHARACTER*13 CLFNISH

#include "fcttim.h"


!     ------------------------------------------------------------------

!*       1.    OPEN AND CHECK FILE.
!              --------------------

!*     1.1   OPEN FILE.

      CLLEC='CADRE CLIMAT    '
      CLFN='Const.Clim'
      WRITE(UNIT=NULOUT,FMT='(A)')
     & ' GRIDPOINT CLIMATOLOGIC INPUT DATA TO BE READ FROM FILE  '
      IUNTIN = NULCL1
      INBARI=0
      CALL FAITOU(IREP,IUNTIN,.TRUE.,CLFN,'OLD',.TRUE.,
     & .TRUE.,1,1,INBARI,CLLEC)
      CALL LFIMST(IREP,IUNTIN,.FALSE.)
      IF (LRFILAF) THEN
        CALL LFILAF(IREP,IUNTIN,.FALSE.)
      ENDIF

!*     1.2   READ AND TEST MONTH

      CALL FADIES(IREP,IUNTIN,IDATEF)
      WRITE(NULOUT,*)
     & ' YOU READ CLIMATOLOGIC FIELDS FOR THE MONTH : ',IDATEF(2)
      IF (LFPMOIS) THEN
        CLFNISH='ICMSH'//CNMEXP(1:4)//'INIT'
        IUNTIN2=NINISH
        CLLEC2='CADRE LECTURE   '
        INBARI=0
        CALL FAITOU(IREP,IUNTIN2,.TRUE.,CLFNISH,'OLD',.TRUE.,
     &   .TRUE.,1,1,INBARI,CLLEC2)
        CALL LFIMST(IREP,IUNTIN2,.FALSE.)
        CALL FADIES(IREP,IUNTIN2,IDATES)
        CALL FAIRME(IREP,IUNTIN2,'UNKNOWN')
        WRITE(NULOUT,*) ' MONTH OF THE FILE : ',IDATES(2)
        IF (IDATEF(2).NE.IDATES(2)) THEN
          WRITE(NULOUT,*)
     &    'SOURCE CLIM. AND INITIAL FILE DISAGREE ON MONTH'
          CALL ABOR1('SUGRCLIASM : ABOR1 CALLED')
        ENDIF
      ELSE
        IMOI=NMM(NINDAT)
        WRITE(NULOUT,*) ' MONTH OF THE MODEL : ',IMOI
        IF (IDATEF(2).NE.IMOI) THEN
          WRITE(NULOUT,*)
     &    'CLIMATOLOGY AND MODEL DISAGREE ON MONTH'
          CALL ABOR1('SUGRCLIASM : ABOR1 CALLED')
        ENDIF
      ENDIF


!*    1.3   READ AND TEST FRAME

      ZEPS=EPSILON(1.)*10000.
      IF (.NOT.LELAM) THEN
        CALL CHIEN(CLLEC,NSTTYP,RMUCEN,RLOCEN,RSTRET,NSMAX,NDGL,
     &   NDLON,NLOEN,NMEN,ZGEMU,NHTYP,NFLEVG,VP00,VALH,
     &   VBH,NQUAD,-1,NDGSA,NDGEN,ZEPS,LLFICP,
     &   NULOUT)
      ELSE
        CALL CCHIEN (CLLEC,IUNTIN,-1)
        LLFICP=.FALSE.
      ENDIF

      IF (LLFICP) THEN
        WRITE(NULOUT,FMT='(A)') ' FILE CONTAINS POLES '
      ELSE
        WRITE(NULOUT,FMT='(A)') ' FILE DOES NOT CONTAIN POLES '
      ENDIF
      KDEB2=1
      KFIN=NDGL
      IF (LLFICP) THEN
        IINDEX=NLOEN(1)
      ELSE
        IINDEX=0
      ENDIF

!     ----------------------------------------------------------------

!      2.    READ IN CLIMATOLOGIC FIELDS.
!            ----------------------------

      IFIELD=KFIRST-1


!*     2.1   VCLIX
      DO JV=1,NVCLIX
        IFIELD=IFIELD+1
        INDEX=IINDEX
        IF(CVCLIX(JV).NE.'                '.AND..NOT.LMCC01) THEN
          CALL FACILE(IREP,IUNTIN,CVCLIX(JV)(1:4),1,
     &     CVCLIX(JV)(5:),ZREAL,.FALSE.)

          DO JGL=KDEB2,KFIN
            DO JLON=1,NLOEN(JGL)
              PFIELD(NSTAGP(JGL)+JLON,IFIELD) = ZREAL(INDEX+JLON)
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
          WRITE(NULOUT,'(2X,A,'' READ FROM CLIMATE FILE'',
     &     '' INTO VCLIX '',I2.2,1X,I3.3)') CVCLIX(JV),JV,
     &     NFLDPTP(IFIELD)
        ENDIF
      ENDDO



!     ----------------------------------------------------------------

!*     3.  CLOSE FILE
!          ----------
      CALL FAIRME(IREP,IUNTIN,'UNKNOWN')

!     ----------------------------------------------------------------


      RETURN
      END SUBROUTINE SUGRCLIASM
