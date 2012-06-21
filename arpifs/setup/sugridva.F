      SUBROUTINE SUGRIDVA(KFILE,KDEB2,KFIN,KGP,PFIELD)


      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NDLSM    ,NFLEVG   ,NSMAX
      USE YOMDPHY  , ONLY : NVSF     ,NVCLIP   ,NVCLIV
      USE YOMLUN   , ONLY : NULOUT   ,NULCL1
      USE YOMCT0   , ONLY : CNMEXP   ,NQUAD    ,LRPOLE
      USE YOMRIP   , ONLY : NINDAT
      USE YOMCST   , ONLY : RDAY
      USE YOMGEM   , ONLY : NLOEN    ,NMEN     ,VALH     ,VBH      ,
     &            NSTTYP   ,NHTYP    ,RMUCEN   ,RLOCEN   ,RSTRET   ,VP00
      USE YOMPHYDS , ONLY : CVARSF   ,CVCLIP   ,CVCLIV

#ifdef DOC

!**** *SUGRIDVA*  - Initialize some gridpoint fields from *FA*

!     Purpose.
!     --------
!           Initialize some gridpoint fields of the model from FA.

!**   Interface.
!     ----------
!        *CALL* *SUGRIDVA(...)*

!        Explicit arguments : KFILE - indicator for which file is to be read
!        ------------------           KFILE = 6 climatology 
!                             KDEB2 - first latitude to be read from file
!                             KFIN  - last latitude to be read from file
!                             KGP   - dimension for PFIELD
!                             PFIELD - array for fields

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
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

      REAL ZREAL(NDLON*(NDGL+2))
      REAL PFIELD(0:NDLSM,KGP,NDGSA:NDGEN)
      REAL ZGEMU(NDGSA:NDGEN)
      INTEGER IDATEF(11)
      CHARACTER CLLEC*16, CLCLIM*13

#include "fcttim.h"

!     ------------------------------------------------------------------
!*       1.    OPEN AND CHECK FILE.
!              --------------------

!*       1.1   OPEN FILE.
      CLLEC='CADRE LECTURE   '
      IF (KFILE.EQ.6) THEN
        WRITE(NULOUT,*) ' GRIDPOINT DATA TO BE READ FROM CLIM. FILE'
        IUNIT = NULCL1
        CLCLIM = 'ICMSH'//CNMEXP(1:4)//'CLIM'
        CALL FAITOU(IREP,IUNIT,.TRUE.,CLCLIM,'UNKNOWN',.TRUE.,
     &              .FALSE.,0,INMAX,INMAX,CLLEC)
      ELSE
        WRITE(*,'('' INVALID ARGUMENT TO SUGRIDVA, KFILE='',I6)')KFILE
        CALL ABOR1('SUGRIDVA: ABOR1 CALLED')
      ENDIF

!*    1.2   READ AND TEST
      ZEPS=1.E-10
      CALL CHIEN(CLLEC,NSTTYP,RMUCEN,RLOCEN,RSTRET,NSMAX,NDGL,NDLON,
     &           NLOEN,NMEN,ZGEMU,NHTYP,NFLEVG,VP00,VALH,VBH,LRPOLE,
     &           NQUAD,-1,NDGSA,NDGEN,ZEPS,LLFICP,NULOUT)
      CALL FADIES(IREP,IUNIT,IDATEF)
      IMOI=NMM(NINDAT)
      WRITE(NULOUT,*) 
     &     ' YOU READ CLIMAT. FIELDS FOR MONTH : ',IDATEF(2),
     &     '  MONTH OF MODEL : ',IMOI
      IF (IDATEF(2).NE.IMOI)
     &  CALL ABOR1(' MONTH DIFFER BETWEEN CLIM AND MODEL')

!*    1.3  POLE POINTS
      LLPOLE=LRPOLE.AND.NDGSA.LT.0
      IF (LLFICP) THEN
        WRITE(NULOUT,*) ' FILE CONTAINS POLES'
        IDEB1=0
        IF (LLPOLE) THEN
          WRITE(NULOUT,*) ' MODEL CONTAINS POLES'
          KDEB2=0
          KFIN=NDGL+1
        ELSE
          WRITE(NULOUT,*) ' MODEL DOES NOT CONTAINS POLES'
          KDEB2=1
          KFIN=NDGL
        ENDIF
      ELSE
        WRITE(NULOUT,*) ' FILE DOES NOT CONTAIN POLES'
        IDEB1=1
        KDEB2=1
        KFIN=NDGL
      ENDIF
      IF (LLFICP.AND..NOT.LLPOLE ) THEN
        IINDEX=NLOEN(1)
      ELSE
        IINDEX=0
      ENDIF

!     ------------------------------------------------------------------
!        2.    READ IN CLIMATOLOGICAL FIELDS.
!              ------------------------------

      IFIELD= 0

!*       2.1   VARSF
      DO JV=1,NVSF
        IFIELD = IFIELD+1
        INDEX = IINDEX
        IF (CVARSF(JV).NE.'                ') THEN
          CALL LFINFO(IREP,IUNIT,CVARSF(JV),ILEN,IPOS)
          IF (ILEN.GT.0) THEN      
            CALL FACILE(IREP,IUNIT,CVARSF(JV)(1:4),1,CVARSF(JV)(5:),
     &       ZREAL,.FALSE.)
            WRITE(NULOUT,'('' CHAMP LU DANS LE FICHIER CLIM : '',
     &       ''VARSF('',I2.2,'') - '',A)') JV,CVARSF(JV)
          ELSE
            DO J=1,NDLON*(NDGL+2)
              ZREAL(J)= 0.
            ENDDO
            WRITE(NULOUT,'('' CHAMP MANQUANT DANS LE FICHIER CLIM : '',
     &       ''VARSF('',I2.2,'') MIS A 0. - '',A)') JV,CVARSF(JV)
          ENDIF
          DO JGL=KDEB2,KFIN
            DO JLON=1,NLOEN(JGL)
              PFIELD(JLON,IFIELD,JGL) = ZREAL(INDEX+JLON)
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
     &       ZREAL,.FALSE.)
            WRITE(NULOUT,'('' CHAMP LU DANS LE FICHIER CLIM : '',
     &       ''VCLIP('',I2.2,'') - '',A)') JV,CVCLIP(JV)
          ELSE
            DO J=1,NDLON*(NDGL+2)
              ZREAL(J)= 0.
            ENDDO
            WRITE(NULOUT,'('' CHAMP MANQUANT DANS LE FICHIER CLIM : '',
     &       ''VCLIP('',I2.2,'') MIS A 0. - '',A)') JV,CVCLIP(JV)
          ENDIF
          DO JGL=KDEB2,KFIN
            DO JLON=1,NLOEN(JGL)
              PFIELD(JLON,IFIELD,JGL) = ZREAL(INDEX+JLON)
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
     &       ZREAL,.FALSE.)
            WRITE(NULOUT,'('' CHAMP LU DANS LE FICHIER CLIM : '',
     &       ''VCLIV('',I2.2,'') - '',A)') JV,CVCLIV(JV)
          ELSE
            DO J=1,NDLON*(NDGL+2)
              ZREAL(J)= 0.
            ENDDO
            WRITE(NULOUT,'('' CHAMP MANQUANT DANS LE FICHIER CLIM : '',
     &       ''VCLIV('',I2.2,'') MIS A 0. - '',A)') JV,CVCLIV(JV)
          ENDIF
          DO JGL=KDEB2,KFIN
            DO JLON=1,NLOEN(JGL)
              PFIELD(JLON,IFIELD,JGL) = ZREAL(INDEX+JLON)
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
      END SUBROUTINE SUGRIDVA
