      SUBROUTINE ESPFPSM


      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : LIOGAUX
      USE YOMDIM   , ONLY : NDGL     ,NDLON    ,NSPEC2   ,NFPAUXB  ,
     &            NDGSAL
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
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,NBDYSZG  ,NGPTOT
      USE YOMGC    , ONLY : GM

#ifdef DOC

!**** *ESPFPSM*  - PRE-TREATMENT FOR FULL-POS SPECTRAL OUTPUT IN CASE 
!                OF PLANE GEOMETRY AND IN SHARED MEMORY ENVIRONMENT

!     PURPOSE.
!     --------
!        To transform reduced wind-related fields into "real" values
!        Warning : the model is supposed to be limitted-area model
!        So no poles rows are expected.

!**   INTERFACE.
!     ----------
!       *CALL* *ESPFPSM*

!        EXPLICIT ARGUMENTS
!        --------------------

!        IMPLICIT ARGUMENTS
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 96-01-15 named espfp
!        MODIFIED : 98-01-14 (C. Fischer) change size of ZREAL + make espfpsm
!        R. El Khatib 98-12-15 : break away from poles in INCGPF
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)


      REAL ZREAL (NDLON*(NDGL+2),MIN(NFPXFLD,NFPAUXB))
      REAL ZREELG(NGPTOT,MIN(NFPXFLD,NFPAUXB))
      REAL ZSGM(NBDYSZG),     ZSGM2(NBDYSZG) 
      REAL ZGGM(NDLON*NDGL), ZGGM2(NDLON*NDGL) 
      INTEGER IFLDPTP(NFPAUXB)
      REAL ZSPEC(NSPEC2), ZREEL(NBDYSZG)

      INTERFACE
#include "extgpf.h"
      END INTERFACE

!     ------------------------------------------------------------------

!*       1. PREPARATIONS
!           ------------

      ZREAL=0.
      INDEX=0
      DO JGL=1,NDGL
        DO JLON=1,NLOEN(JGL)
          INDEX=INDEX+1
          ZSGM (JLON+NSTAGP(JGL))=GM(JLON+NSTAGP(JGL))
          ZSGM2(JLON+NSTAGP(JGL))=GM(JLON+NSTAGP(JGL))*GM(JLON+
     &     NSTAGP(JGL))
          ZGGM (INDEX)=GM(JLON+NSTAGP(JGL))
          ZGGM2(INDEX)=GM(JLON+NSTAGP(JGL))*GM(JLON+NSTAGP(JGL))
        ENDDO 
      ENDDO
      IGP=INDEX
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
            CALL ESPEREESM(1,1,ZSPEC,ZREEL)
            DO JGL=1,NDGL
              DO JLON=1,NLOEN(JGL)
                ZREEL(JLON+NSTAGP(JGL))=ZREEL(JLON+NSTAGP(JGL))*
     &           ZSGM(JLON+NSTAGP(JGL))
              ENDDO
            ENDDO
            CALL EREESPESM(1,1,ZSPEC,ZREEL)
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
            CALL ESPEREESM(1,1,ZSPEC,ZREEL)
            DO JGL=1,NDGL
              DO JLON=1,NLOEN(JGL)
                ZREEL(JLON+NSTAGP(JGL))=ZREEL(JLON+NSTAGP(JGL))*
     &           ZSGM(JLON+NSTAGP(JGL))
              ENDDO
            ENDDO
            CALL EREESPESM(1,1,ZSPEC,ZREEL)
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
          CALL ESPEREESM(1,1,ZSPEC,ZREEL)
          DO JGL=1,NDGL
            DO JLON=1,NLOEN(JGL)
              ZREEL(JLON+NSTAGP(JGL))=ZREEL(JLON+NSTAGP(JGL))*
     &         ZSGM2(JLON+NSTAGP(JGL))
            ENDDO
          ENDDO
          CALL EREESPESM(1,1,ZSPEC,ZREEL)
          DO JSE=1,NSPEC2
            SPDFP(JFLD,JSE)=ZSPEC(JSE)
          ENDDO
        ENDIF
      ENDDO


!*       5. SCAN UNFITTED FIELDS
!           --------------------


      IF (NAUXFPL.GT.0) THEN
        DO JFLD=1,NFPAUXB
          IFLDPTP(JFLD)=JFLD
        ENDDO 
        IFIELDST=NAUXFPL
        IFLDSCH=MIN(NFPXFLD,NAUXFPL)
        ICHUNKS=(IFIELDST-1)/IFLDSCH+1
        DO JCH=1,ICHUNKS
          IBF=(JCH-1)*IFLDSCH+1
          IEF=MIN(JCH*IFLDSCH,IFIELDST)
          INF=IEF-IBF+1
          LLIO=LIOGAUX.AND.NFPAUXB.GT.0
          CALL EXTGPF(INF,NFPAUXB,NIOGAUX,NIOBFGX,NBLIOGX,LLIO,
     &    GAUXBUF,NLENAUXB,NSTAAUXB,IFLDPTP,IBF,NPCKFGX,NEXPBGX,
     &    ZREAL)
          DO JFLD=IBF,IEF
            IFLD=NFLDFPXL(JFLD)
            LLUPPER=(JFLD.LE.NAUX3FPL)
            IF (LLUPPER) THEN
              IF (CNAM3DS(IFLD).EQ.CNU.OR.
     &          CNAM3DS(IFLD).EQ.CNV) THEN
                WRITE(NULOUT,FMT='(A12)') CNAM3DS(IFLD) 
                DO JI=1,IGP
                  ZREAL(JI,JFLD-IBF+1)=ZREAL(JI,JFLD-IBF+1)*ZGGM(JI)
                ENDDO
              ELSEIF (CNAM3DS(IFLD).EQ.CNVOR.OR.
     &                CNAM3DS(IFLD).EQ.CNDIV.OR.
     &                CNAM3DS(IFLD).EQ.CNSTD.OR.
     &                CNAM3DS(IFLD).EQ.CNSHD.OR.
     &                CNAM3DS(IFLD).EQ.CNABS) THEN
                DO JI=1,IGP
                  ZREAL(JI,JFLD-IBF+1)=ZREAL(JI,JFLD-IBF+1)*ZGGM2(JI)
                ENDDO
                WRITE(NULOUT,FMT='(A12)') CNAM3DS(IFLD) 
              ENDIF
            ELSE
              IF (CNAM2DS(IFLD).EQ.CNSU1.OR.
     &            CNAM2DS(IFLD).EQ.CNSU2) THEN
                DO JI=1,IGP
                  ZREAL(JI,JFLD-IBF+1)=ZREAL(JI,JFLD-IBF+1)*ZGGM(JI)
                ENDDO
                WRITE(NULOUT,FMT='(A16)') CNAM2DS(IFLD) 
              ENDIF
            ENDIF
          ENDDO
          DO JF=1,INF
            ZREELG(1:NGPTOT,JF)=ZREAL(1:NGPTOT,JF)
          ENDDO
          CALL INCGPF(INF,NFPAUXB,NIOGAUX,NIOBFGX,NBLIOGX,LLIO,GAUXBUF,
     &     NLENAUXB,NSTAAUXB(NDGSAL),IFLDPTP,IBF,NPCKFGX,NEXPBGX,ZREELG)
        ENDDO
      ENDIF


      WRITE(NULOUT,FMT='(''... DONE '')')

      RETURN
      END SUBROUTINE ESPFPSM
