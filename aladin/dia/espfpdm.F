      SUBROUTINE ESPFPDM


      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : LIOGAUX
      USE YOMDIM   , ONLY : NDGSAL   ,NSPEC2   ,NFPAUXB  ,NPROMA   ,
     &            NGPBLKS
      USE YOMAFN   , ONLY : CNAM3DS  ,CNAM2DS  ,CNU      ,CNV      ,
     &            CNVOR    ,CNDIV    ,CNABS    ,CNSTD    ,CNSHD    ,
     &            CNSU1    ,CNSU2
      USE YOMFPIOS , ONLY : NFPXFLD
      USE YOMFP4L  , ONLY : NFLDAFPL ,NFLDDFPL ,NFLDFPXL ,NAUXFPL  ,
     &            NAUX3FPL ,NGT0FPL  ,NGT03FPL ,NSPAFPL  ,NSPDFPL
      USE YOMFPSP  , ONLY : SPAFP    ,SPDFP
      USE YOMAUXB  , ONLY : NLENAUXB ,GAUXBUF  ,NSTAAUXB
      USE YOMIOS   , ONLY : NIOGAUX  ,NBLIOGX  ,NIOBFGX  ,NPCKFGX  ,
     &            NEXPBGX
      USE YOMGEM   , ONLY : NGPTOT
      USE YOMGC    , ONLY : GM
      USE YOMSC2   , ONLY : NLATPBF

#ifdef DOC

!**** *ESPFPDM*  - PRE-TREATMENT FOR FULL-POS SPECTRAL OUTPUT IN CASE 
!                OF PLANE GEOMETRY AND IN DISTRIBUTED MEMORY ENVIRONMENT

!     PURPOSE.
!     --------
!        To transform reduced wind-related fields into "real" values
!        Warning : the model is supposed to be limitted-area model
!        So no poles rows are expected.

!**   INTERFACE.
!     ----------
!       *CALL* *ESPFPDM*

!        EXPLICIT ARGUMENTS
!        --------------------

!        IMPLICIT ARGUMENTS
!        --------------------

!     METHOD.
!     -------
!        this routine is inspired by ESPFPSM, MAXGPFV, SUGRXFUDM, SUSPECADM

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        C. FISCHER *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 98-01-14
!        Modified : June 1998 by P. Le Moigne: call to sc2rdg and sc2wrg
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)


      REAL ZREAL (NPROMA*NGPBLKS,NFPAUXB)
      REAL ZPKBUF(NPROMA,NFPAUXB)
      REAL ZSPEC(NSPEC2), ZREEL(NGPTOT)
      REAL ZGM2(NGPTOT)

      INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
      END INTERFACE
!     ------------------------------------------------------------------

!*       1. PREPARATIONS
!           ------------

      ZREAL=0.
      ZPKBUF=0.
      ZGM2=0.

      ZGM2(1:NGPTOT) = GM(1:NGPTOT)*GM(1:NGPTOT)
      WRITE(NULOUT,
     &  FMT='(''CONVERSION TO REAL WIND RELATED FIELDS ...'')')


!*       2. UNDERIVED FITTED POST-PROCESSED FIELDS
!           --------------------------------------

      ISPA2L=NGT0FPL-NGT03FPL
      DO JFLD=1,NSPAFPL
        IFLD=NFLDAFPL(JFLD)
        LLUPPER=(JFLD.LE.NSPAFPL-ISPA2L)
        IF (LLUPPER) THEN
          IF (CNAM3DS(IFLD).EQ.CNU.OR.
     &        CNAM3DS(IFLD).EQ.CNV) THEN
            WRITE(NULOUT,FMT='(A12)') CNAM3DS(IFLD)
            DO JSE=1,NSPEC2
              ZSPEC(JSE)=SPAFP(JFLD,JSE)
            ENDDO
            CALL ESPEREEDM(1,1,ZSPEC,ZREEL)
            ZREEL(1:NGPTOT)=ZREEL(1:NGPTOT)*
     &           GM(1:NGPTOT)
            CALL EREESPEDM(1,1,ZSPEC,ZREEL)
            DO JSE=1,NSPEC2
              SPAFP(JFLD,JSE)=ZSPEC(JSE)
            ENDDO
          ENDIF
        ELSE
          IF (CNAM2DS(IFLD).EQ.CNSU1.OR.
     &        CNAM2DS(IFLD).EQ.CNSU2) THEN
            WRITE(NULOUT,FMT='(A16)') CNAM2DS(IFLD) 
            DO JSE=1,NSPEC2
              ZSPEC(JSE)=SPAFP(JFLD,JSE)
            ENDDO
            CALL ESPEREEDM(1,1,ZSPEC,ZREEL)
            ZREEL(1:NGPTOT)=ZREEL(1:NGPTOT)*
     &           GM(1:NGPTOT)
            CALL EREESPEDM(1,1,ZSPEC,ZREEL)
            DO JSE=1,NSPEC2
              SPAFP(JFLD,JSE)=ZSPEC(JSE)
            ENDDO
          ENDIF
        ENDIF
      ENDDO

!*       3. DERIVED FITTED POST-PROCESSED FIELDS
!           ------------------------------------

      DO JFLD=1,NSPDFPL
        IFLD=NFLDDFPL(JFLD)
        IF (CNAM3DS(IFLD).EQ.CNVOR.OR.
     &      CNAM3DS(IFLD).EQ.CNDIV.OR.
     &      CNAM3DS(IFLD).EQ.CNSTD.OR.
     &      CNAM3DS(IFLD).EQ.CNSHD.OR.
     &      CNAM3DS(IFLD).EQ.CNABS) THEN
          WRITE(NULOUT,FMT='(A12)') CNAM3DS(IFLD) 
          DO JSE=1,NSPEC2
            ZSPEC(JSE)=SPDFP(JFLD,JSE)
          ENDDO
          CALL ESPEREEDM(1,1,ZSPEC,ZREEL)
          ZREEL(1:NGPTOT)=ZREEL(1:NGPTOT)*
     &         ZGM2(1:NGPTOT)
          CALL EREESPEDM(1,1,ZSPEC,ZREEL)
          DO JSE=1,NSPEC2
            SPDFP(JFLD,JSE)=ZSPEC(JSE)
          ENDDO
        ENDIF
      ENDDO


!*       5. SCAN UNFITTED FIELDS
!           --------------------


      IF (NAUXFPL.GT.0) THEN
        DO JKGLO=1,NGPTOT,NPROMA
          IST=1
          IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
          IPCT=NLATPBF(1)
          LLIO=LIOGAUX.AND.NFPAUXB.GT.0
          CALL SC2RDG(NPROMA,IPCT,NFPAUXB,NIOGAUX,NDGSAL,
     &      GAUXBUF,NLENAUXB,NSTAAUXB(IPCT),JKGLO,
     &      LLIO,IST,IEND,NPCKFGX,NEXPBGX,ZPKBUF)
          DO JJ = IST,IEND
            DO JJFLD = 1,NFPAUXB
              ZREAL(JKGLO+JJ-1,JJFLD) =
     &         ZPKBUF(JJ,JJFLD)
            ENDDO
          ENDDO
        ENDDO
        DO JFLD=1,NAUXFPL
          IFLD=NFLDFPXL(JFLD)
          LLUPPER=(JFLD.LE.NAUX3FPL)
          IF (LLUPPER) THEN
            IF (CNAM3DS(IFLD).EQ.CNU.OR.
     &          CNAM3DS(IFLD).EQ.CNV) THEN
              WRITE(NULOUT,FMT='(A12)') CNAM3DS(IFLD) 
              DO JI=1,NGPTOT
                ZREAL(JI,JFLD)=ZREAL(JI,JFLD)*GM(JI)
              ENDDO
            ELSEIF (CNAM3DS(IFLD).EQ.CNVOR.OR.
     &              CNAM3DS(IFLD).EQ.CNDIV.OR.
     &              CNAM3DS(IFLD).EQ.CNSTD.OR.
     &              CNAM3DS(IFLD).EQ.CNSHD.OR.
     &              CNAM3DS(IFLD).EQ.CNABS) THEN
              DO JI=1,NGPTOT
                ZREAL(JI,JFLD)=ZREAL(JI,JFLD)*ZGM2(JI)
              ENDDO
              WRITE(NULOUT,FMT='(A12)') CNAM3DS(IFLD) 
            ENDIF
          ELSE
            IF (CNAM2DS(IFLD).EQ.CNSU1.OR.
     &          CNAM2DS(IFLD).EQ.CNSU2) THEN
              DO JI=1,NGPTOT
                ZREAL(JI,JFLD)=ZREAL(JI,JFLD)*GM(JI)
              ENDDO
              WRITE(NULOUT,FMT='(A16)') CNAM2DS(IFLD) 
            ENDIF
          ENDIF
        ENDDO
        DO JKGLO = 1,NGPTOT,NPROMA
          IST=1
          IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
          IPCT=NLATPBF(1)
          LLIO=LIOGAUX.AND.NFPAUXB.GT.0
          DO JJ = IST,IEND
            DO JJFLD = 1,NFPAUXB
              ZPKBUF(JJ,JJFLD) =
     &         ZREAL(JKGLO+JJ-1,JJFLD)
            ENDDO
          ENDDO
          CALL SC2WRG(NPROMA,IPCT,NFPAUXB,NIOGAUX,NDGSAL,GAUXBUF,
     &    NLENAUXB,NSTAAUXB(IPCT),JKGLO,LLIO,IST,IEND,
     &    NPCKFGX,NEXPBGX,ZPKBUF)
        ENDDO
      ENDIF


      WRITE(NULOUT,FMT='(''... DONE '')')

      RETURN
      END SUBROUTINE ESPFPDM
