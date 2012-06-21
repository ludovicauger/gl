      SUBROUTINE SUGRIDVASM(KDEB,KFIN,KGP,PFIELD)


      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NFLEVG   ,NSMAX
      USE YOMDPHY  , ONLY : NVSF     ,NVCLIP   ,NVCLIV
      USE YOMLUN   , ONLY : NULOUT   ,NULCL1
      USE YOMCT0   , ONLY : CNMEXP   ,NQUAD    ,LELAM
      USE YOMRIP   , ONLY : NINDAT
      USE YOMCST   , ONLY : RDAY
      USE YOMGEM   , ONLY : NLOEN    ,NMEN     ,NSTAGP   ,VALH     ,
     &            VBH      ,NSTTYP   ,NHTYP    ,NBDYSZ   ,RMUCEN   ,
     &            RLOCEN   ,RSTRET   ,VP00
      USE YOMPHYDS , ONLY : CVARSF   ,CVCLIP   ,CVCLIV

#ifdef DOC

!**** *SUGRIDVASM*  - Initialize some gridpoint fields from *FA*

!     Purpose.
!     --------
!           Initialize some gridpoint fields of the model from FA.

!**   Interface.
!     ----------
!        *CALL* *SUGRIDVASM(...)*

!        Explicit arguments : 
!        ------------------      
!                             KDEB  - first latitude to be read from file
!                             KFIN  - last latitude to be read from file
!                             KGP   - dimension for PFIELD
!                             PFIELD- array for fields

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.     FAITOU,FACILE,FADIES,FALSIF,LFIMST - handle ARPEGE file
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17

!     Author.
!     -------
!        D. Giard  *METEO-FRANCE* , from SUGRIDA

!     Modifications.
!     --------------
!        Original : 95-08-09  reads monthly gridpoint fields
!        D. Giard : 07->11-97 updating
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of LRPOLE in YOMCT0.
!          - removal of LLPOLE and code under LRPOLE, LLPOLE.
!          - removal of LRPOLE in 'CALL CHIEN'.
!          - one can read ARPEGE files with or without
!            poles, but polar values are never copied
!            in array PFIELD from now on.
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

      REAL PFIELD(NBDYSZ,KGP)
!     * Remark: the actual useful dimension for ZREAL is:
!        NLOENG(1)+NGPTOTG+NLOENG(NDGLG) if ARPEGE file has poles.
!        NGPTOTG if ARPEGE file has no poles.
!       NDLON*(NDGL+2) is currently let for consistency with some loops on J.
      REAL ZREAL(NDLON*(NDGL+2)),ZGEMU(NDGSA:NDGEN)
      INTEGER IDATEF(11)
      CHARACTER CLLEC*16, CLCLIM*13

#include "fcttim.h"

!     ------------------------------------------------------------------
!*       1.    OPEN AND CHECK FILE.
!              --------------------

!*       1.1   OPEN FILE.

      CLLEC='CADRE LECTURE   '
      WRITE(NULOUT,*) ' GRIDPOINT DATA TO BE READ FROM CLIM. FILE'
      IUNIT = NULCL1
      CLCLIM = 'ICMSH'//CNMEXP(1:4)//'CLIM'
      CALL FAITOU(IREP,IUNIT,.TRUE.,CLCLIM,'UNKNOWN',.TRUE.,
     &            .FALSE.,1,INMAX,INMAX,CLLEC)

!*    1.2   READ AND TEST

      ZEPS=1.E-10
      LLFICP=.FALSE.
      IF (.NOT.LELAM) THEN
        CALL CHIEN(CLLEC,NSTTYP,RMUCEN,RLOCEN,RSTRET,NSMAX,NDGL,NDLON,
     &             NLOEN,NMEN,ZGEMU,NHTYP,NFLEVG,VP00,VALH,VBH,
     &             NQUAD,-1,NDGSA,NDGEN,ZEPS,LLFICP,NULOUT)
      ELSE
        CALL CCHIEN (CLLEC,IUNIT,-1)
      ENDIF

      CALL FADIES(IREP,IUNIT,IDATEF)
      IMOI=NMM(NINDAT)
      WRITE(NULOUT,*) 
     &     ' YOU READ CLIMAT. FIELDS FOR MONTH : ',IDATEF(2),
     &     '  MONTH OF MODEL : ',IMOI
      IF (IDATEF(2).NE.IMOI)
     &  CALL ABOR1(' MONTH DIFFER BETWEEN CLIM AND MODEL')

!*    1.3  POLE POINTS

      IF (LLFICP) THEN
        WRITE(NULOUT,*) ' FILE CONTAINS POLES'
      ELSE
        WRITE(NULOUT,*) ' FILE DOES NOT CONTAIN POLES'
      ENDIF
      KDEB=1
      KFIN=NDGL
      IF (LLFICP) THEN
        IINDEX=NLOEN(1)
      ELSE
        IINDEX=0
      ENDIF

!     ------------------------------------------------------------------
!        2.    READ IN CLIMATOLOGICAL FIELDS.
!              ------------------------------

      ILEN=0
      IFIELD= 0

!*       2.1   VARSF

      DO JV=1,NVSF
        IFIELD = IFIELD+1
        INDEX = IINDEX
        IF (CVARSF(JV).NE.'                ') THEN
          CALL LFINFO(IREP,IUNIT,CVARSF(JV),ILEN,IPOS)
          IF (ILEN.GT.0) THEN      
            CALL FACILE(IREP,IUNIT,CVARSF(JV)(1:4),1,CVARSF(JV)(5:),
     &                  ZREAL,.FALSE.)
            WRITE(NULOUT,'('' CHAMP LU DANS LE FICHIER CLIM : '',
     &            ''VARSF('',I2.2,'') - '',A)') JV,CVARSF(JV)
          ELSE
            DO J=1,NDLON*(NDGL+2)
              ZREAL(J)= 0.
            ENDDO
            WRITE(NULOUT,'('' CHAMP MANQUANT DANS LE FICHIER CLIM : '',
     &           ''VARSF('',I2.2,'') MIS A 0. - '',A)') JV,CVARSF(JV)
          ENDIF
          DO JGL=KDEB,KFIN
            DO JLON=1,NLOEN(JGL)
              PFIELD(NSTAGP(JGL)+JLON,IFIELD) = ZREAL(INDEX+JLON)
            ENDDO
            INDEX = INDEX+NLOEN(JGL)
          ENDDO
        ENDIF
      ENDDO

!*       2.2   VCLIP

      DO JV=1,NVCLIP
        IFIELD = IFIELD+1
        INDEX = IINDEX
        IF (CVCLIP(JV).NE.'                ') THEN
          CALL LFINFO(IREP,IUNIT,CVCLIP(JV),ILEN,IPOS)
          IF (ILEN.GT.0) THEN      
            CALL FACILE(IREP,IUNIT,CVCLIP(JV)(1:4),1,CVCLIP(JV)(5:),
     &                  ZREAL,.FALSE.)
            WRITE(NULOUT,'('' CHAMP LU DANS LE FICHIER CLIM : '',
     &            ''VCLIP('',I2.2,'') - '',A)') JV,CVCLIP(JV)
          ELSE
            DO J=1,NDLON*(NDGL+2)
              ZREAL(J)= 0.
            ENDDO
            WRITE(NULOUT,'('' CHAMP MANQUANT DANS LE FICHIER CLIM : '',
     &            ''VCLIP('',I2.2,'') MIS A 0. - '',A)') JV,CVCLIP(JV)
          ENDIF
          DO JGL=KDEB,KFIN
            DO JLON=1,NLOEN(JGL)
              PFIELD(NSTAGP(JGL)+JLON,IFIELD) = ZREAL(INDEX+JLON)
            ENDDO
            INDEX = INDEX+NLOEN(JGL)
          ENDDO
        ENDIF
      ENDDO

!*       2.3   VCLIV

      DO JV=1,NVCLIV
        IFIELD = IFIELD+1
        INDEX = IINDEX
        IF (CVCLIV(JV).NE.'                ') THEN
          CALL LFINFO(IREP,IUNIT,CVCLIV(JV),ILEN,IPOS)
          IF (ILEN.GT.0) THEN      
            CALL FACILE(IREP,IUNIT,CVCLIV(JV)(1:4),1,CVCLIV(JV)(5:),
     &                  ZREAL,.FALSE.)
            WRITE(NULOUT,'('' CHAMP LU DANS LE FICHIER CLIM : '',
     &            ''VCLIV('',I2.2,'') - '',A)') JV,CVCLIV(JV)
          ELSE
            DO J=1,NDLON*(NDGL+2)
              ZREAL(J)= 0.
            ENDDO
            WRITE(NULOUT,'('' CHAMP MANQUANT DANS LE FICHIER CLIM : '',
     &            ''VCLIV('',I2.2,'') MIS A 0. - '',A)') JV,CVCLIV(JV)
          ENDIF
          DO JGL=KDEB,KFIN
            DO JLON=1,NLOEN(JGL)
              PFIELD(NSTAGP(JGL)+JLON,IFIELD) = ZREAL(INDEX+JLON)
            ENDDO
            INDEX = INDEX+NLOEN(JGL)
          ENDDO
        ENDIF
      ENDDO

!     ------------------------------------------------------------------

!*       3.  CLOSE FILE
!            ----------

      CALL FAIRME(IREP,IUNIT,'UNKNOWN')

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUGRIDVASM
