      SUBROUTINE SUGRIDF(LDFIRST,KFILE,PSPOR,LDINOR,LDSPOR)


      USE YOMLUN   , ONLY : NULOUT
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NPROMA   ,NG3D5
      USE YOMDPHY  , ONLY : NGP      ,NGPP     ,NVOC     ,NVSO     ,
     &            NVEG     ,NVSC     ,NVSG     ,NVRS     ,NVWV     ,
     &            NVXP     ,NVXP2    ,NCOC     ,NCSS     ,NCSV     ,
     &            NCSN     ,NCWV     ,NCXP     ,NVSF     ,NVCLIP   ,
     &            NVCLIV   ,NVCLIX   ,NVCAN
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,NGPTOT   ,NBDYSZ
      USE YOMCT0   , ONLY : N3DINI   ,LIOGPP   ,LARPEGEF ,LRPOLE   ,
     &            LFPOS    ,LTRAJGG  ,LMESSP   ,LCANARI
      USE YOMGPPB  , ONLY : NLENGPPB ,GPPBUF   ,NSTAGPPB
      USE YOMPHY   , ONLY : LSOLV
      USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NCIST    ,NCIEND   ,
     &            NLATPBF  ,NSLBR
      USE YOMIOS   , ONLY : NIOGPP   ,NBLIOGP  ,NIOBFGP  ,NPCKFGP  ,
     &            NEXPBGP
      USE YOMPHYDS , ONLY : OCEANDF  ,SOILBDF  ,VEGETDF  ,SNOWCDF  ,
     &            SNOWGDF  ,RESVRDF  ,WAVESDF  ,EXTRPDF  ,XTRP2DF  ,
     &            VARSFDF  ,VCLIPDF  ,VCLIVDF  ,VCLIXDF  ,FCANRIDF ,
     &            NFLDPTP
      USE PTRGPD   , ONLY : MGPD     ,MVARSF   ,MVFZ0F   ,MVFALBF  ,
     &            MVFEMISF ,MVFVEG   ,MVCLIV   ,MVVRSMIN ,MVVLAI   ,
     &            MVVHV    ,MVVZ0H

#ifdef DOC

!**** *SUGRIDF*  - Routine to initialize the gridpoint fields

!     Purpose.
!     --------
!           Initialize the gridpoint fields of the model.

!**   Interface.
!     ----------
!        *CALL* *SUGRIDF(KFILE)*

!        Explicit arguments :
!        --------------------
!        KFILE : an indicator for which file is to be read
!               KFILE = 0 the CFNISH file is read
!               KFILE = 1 the CFNGSH file is read
!               KFILE = 2 the CFNRF  file is read
!               KFILE = 4 the CFNGG  file is read
!               KFILE = 5 the CFNPL  file is read
!               KFILE = 6 a climat. file is read

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.     SUGRIDASM/DM - read from ARPEGE file
!     ----------     SUGRIDG - read from GRIB file
!                    SUGRCLIA- read climatology from ARPEGE file
!                    SUGRCLIG- read climatology from GRIB file
!                    SUGRIDVA- read climatology from climat. file
!                    SC2WRG  - write gridpoint workfile (buffer)
!                    SC2RDG  - read gridpoint workfile (buffer)
!                    MIOBUFR - IO setup routine (MIO package)
!                    MIOSREC - IO setup routine (MIO package)

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 91-11-15
!                   92-02-29  J.-J. Morcrette (ECMWF physics)
!                   92-03-25   R. El Khatib ( check file with namelist)
!                   92-04-20  R. E.K. and J.-F. G. (reduced grid, etc..)
!                   92-05-05  W. Maurel and P. Le Moigne (vegetation scheme)
!                   93-05-15  M.Hamrud (read from GRIB file)
!                   93-12-10  F.Rabier (write surface fields for trajectory)
!                   94-03-03  R. El Khatib (Full-POS inplementation)
!                   94-10-07  EB and DG (implementation of ISBA)
!                   95-08-10  DG (modify some climatological fields - ISBA)
!                   97-05-02  DG (modify some more fields - ISBA)
!                   97-08-20  DG (call to SUGRIDVA and so on)
!                   97-12-01  R. El Khatib (arg. IFILE to SUGRCLIA)
!                   97-12-01  R. El Khatib (SM/DM to SUCACLIA, SUGRCLIA & SUGRIDVA)
!     ----------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

      REAL PSPOR(:)
! === END OF INTERFACE BLOCK ===

      REAL ZREAL(NDLON*(NDGL+2))
      REAL ZFIELD(NBDYSZ,NGPP+NVSF+NVCLIP+NVCLIV+NVCLIX)
      REAL ZGPP(NPROMA,NGP)

      INTERFACE
#include "sc2wrg.h"
#include "sugridg.h"
#include "sc2rdg.h"
#include "gpnorm2.h"
      END INTERFACE

!     ------------------------------------------------------------------
!*       1.    SET DEFAULT VALUES FOR PROGNOSTIC FIELDS.
!              ----------------------------------------

      IFIELDS=NGPP+NVSF+NVCLIP+NVCLIV+NVCLIX
      DO JFLD=1,IFIELDS
        DO JROF=1,NBDYSZ
          ZFIELD(JROF,JFLD)=0.
        ENDDO
      ENDDO

      LLPOLE=LRPOLE.AND.NDGSA.LT.0
      IF (LLPOLE) THEN
        IGLN=0
        IGLS=NDGL+1
      ELSE
        IGLN=1
        IGLS=NDGL
      ENDIF

!*       1.1   OCEAN

      IFIELD=0
      DO JC=1,NCOC
        DO JV=1,NVOC
          IFIELD=IFIELD+1
          DO JROF=1,NBDYSZ
            ZFIELD(JROF,IFIELD) = OCEANDF(JC,JV)
          ENDDO
        ENDDO
      ENDDO

!*       1.2   SOILB

      DO JC=1,NCSS
        DO JV=1,NVSO
          IFIELD=IFIELD+1
          DO JROF=1,NBDYSZ
            ZFIELD(JROF,IFIELD) = SOILBDF(JC,JV)
          ENDDO
        ENDDO
      ENDDO

!*       1.3   VEGET

      DO JC=1,NCSV
        DO JV=1,NVEG
          IFIELD=IFIELD+1
          DO JROF=1,NBDYSZ
            ZFIELD(JROF,IFIELD) = VEGETDF(JC,JV)
          ENDDO
        ENDDO
      ENDDO

!*       1.4   SNOWC

      DO JC=1,NCSN
        DO JV=1,NVSC
          IFIELD=IFIELD+1
          DO JROF=1,NBDYSZ
            ZFIELD(JROF,IFIELD) = SNOWCDF(JC,JV)
          ENDDO
        ENDDO
      ENDDO

!*       1.5   SNOWG

      DO JV=1,NVSG
        IFIELD=IFIELD+1
        DO JROF=1,NBDYSZ
          ZFIELD(JROF,IFIELD) = SNOWGDF(JV)
        ENDDO
      ENDDO

!*       1.6   RESVR

      DO JV=1,NVRS
        IFIELD=IFIELD+1
        DO JROF=1,NBDYSZ
          ZFIELD(JROF,IFIELD) = RESVRDF(JV)
        ENDDO
      ENDDO

!*       1.7   WAVES

      DO JC=1,NCWV
        DO JV=1,NVWV
          IFIELD=IFIELD+1
          DO JROF=1,NBDYSZ
            ZFIELD(JROF,IFIELD) = WAVESDF(JC,JV)
          ENDDO
        ENDDO
      ENDDO

!*       1.8   EXTRP

      DO JC=1,NCXP
        DO JV=1,NVXP
          IFIELD=IFIELD+1
          DO JROF=1,NBDYSZ
            ZFIELD(JROF,IFIELD) = EXTRPDF(JC,JV)
          ENDDO
        ENDDO
      ENDDO

!*       1.9   XTRP2

      DO JV=1,NVXP2
        IFIELD=IFIELD+1
        DO JROF=1,NBDYSZ
          ZFIELD(JROF,IFIELD) = XTRP2DF(JV)
        ENDDO
      ENDDO

!*       1.10  CANRI

      DO JC=1,NVCAN
        IFIELD=IFIELD+1
        DO JROF=1,NBDYSZ
          ZFIELD(JROF,IFIELD) = FCANRIDF(JC)
        ENDDO
      ENDDO

!     ------------------------------------------------------------------
!*       2.    SET DEFAULT VALUES FOR CLIMATOLOGICAL FIELDS.
!              --------------------------------------------

!*       2.1   VARSF

      DO JV=1,NVSF
        IFIELD=IFIELD+1
        DO JROF=1,NBDYSZ
          ZFIELD(JROF,IFIELD) = VARSFDF(JV)
        ENDDO
      ENDDO

!*       2.2   VCLIP

      DO JV=1,NVCLIP
        IFIELD=IFIELD+1
        DO JROF=1,NBDYSZ
          ZFIELD(JROF,IFIELD) = VCLIPDF(JV)
        ENDDO
      ENDDO

!*       2.3   VCLIV

      DO JV=1,NVCLIV
        IFIELD=IFIELD+1
        DO JROF=1,NBDYSZ
          ZFIELD(JROF,IFIELD) = VCLIVDF(JV)
        ENDDO
      ENDDO

!*       2.4   VCLIX

      DO JV=1,NVCLIX
        IFIELD=IFIELD+1
        DO JROF=1,NBDYSZ
          ZFIELD(JROF,IFIELD) = VCLIXDF(JV)
        ENDDO
      ENDDO

      IF (KFILE.EQ.6) IFIELD=NVSF+NVCLIP+NVCLIV

!     ------------------------------------------------------------------
!*       3.    READ IN FIELDS FROM ARPEGE FILE.
!              -------------------------------

      IDEB=IGLN
      IFIN=IGLS
      IF (LARPEGEF) THEN
        IF (KFILE.NE.6) THEN
          IF (LMESSP) THEN
            CALL SUGRIDADM(LDFIRST,KFILE,IDEB,IFIN,IFIELDS,ZFIELD)
          ELSE
            CALL SUGRIDASM(LDFIRST,KFILE,IDEB,IFIN,IFIELDS,ZFIELD)
          ENDIF
          IF (NVCLIX.GT.0) THEN
            IFIRST=NGPP+NVSF+NVCLIP+NVCLIV+1
            IF (LCANARI) THEN
              IF (LMESSP) THEN
                CALL SUCACLIADM(IDEB,IFIN,IFIELDS,IFIRST,ZFIELD)
              ELSE
                CALL SUCACLIASM(IDEB,IFIN,IFIELDS,IFIRST,ZFIELD)
              ENDIF
            ELSE
              IF (LMESSP) THEN
                CALL SUGRCLIADM(IDEB,IFIN,IFIELDS,IFIRST,ZFIELD)
              ELSE
                CALL SUGRCLIASM(IDEB,IFIN,IFIELDS,IFIRST,ZFIELD)
              ENDIF
            ENDIF
          ENDIF
        ELSE
          IF (LMESSP) THEN
            IFIRST=NGPP+1
            CALL SUGRIDVADM(IDEB,IFIN,IFIELD,IFIRST,ZFIELD)
          ELSE
            CALL SUGRIDVASM(IDEB,IFIN,IFIELD,ZFIELD)
          ENDIF
        ENDIF
      ENDIF

!     ------------------------------------------------------------------
!*       4.    READ IN FIELDS FROM GRIB FILE.
!              -----------------------------

      IF (.NOT.LARPEGEF.AND.N3DINI.EQ.0) THEN
        CALL SUGRIDG(KFILE,IDEB,IFIN,IFIELDS,ZFIELD,
     &               PSPOR,LDINOR,LDSPOR)   
        IF (NVCLIX.GT.0) THEN
          IFIRST=NGPP+NVSF+NVCLIP+NVCLIV+1
          CALL SUGRCLIG(IDEB,IFIN,IFIELDS,IFIRST,ZFIELD)
        ENDIF
      ENDIF

!     ------------------------------------------------------------------
!*       5.    EXTENSIONS.
!              ----------

!*       5.1   MERIDIONAL EXTENSION

      IF (.NOT.LMESSP) THEN
        DO JF=1,IFIELD
          DO JGL=IDEB,IFIN
            ZFIELD(NSTAGP(JGL)+0,JF)=ZFIELD(NSTAGP(JGL)+NLOEN(JGL),JF)
            ZFIELD(NSTAGP(JGL)+NLOEN(JGL)+1,JF)=ZFIELD(NSTAGP(JGL)+1,JF)
            ZFIELD(NSTAGP(JGL)+NLOEN(JGL)+2,JF)=ZFIELD(NSTAGP(JGL)+2,JF)
          ENDDO
        ENDDO

!*       5.2   COMPUTE POLE POINTS AS MEAN OF NEAREST ROW

        IF (IDEB.EQ.1.AND.LLPOLE) THEN
          DO JF=1,IFIELD
            ZNP=0.0
            ZSP=0.0
            DO JLON=1,NLOEN(1)
              ZNP=ZNP+ZFIELD(NSTAGP(1)+JLON,JF)/NLOEN(1)
              ZSP=ZSP+ZFIELD(NSTAGP(NDGL)+JLON,JF)/NLOEN(1)
            ENDDO
            DO JLON=0,NLOEN(1)+2
              ZFIELD(NSTAGP(0)+JLON,JF)=ZNP
              ZFIELD(NSTAGP(NDGL+1)+JLON,JF)=ZSP
            ENDDO
          ENDDO
        ENDIF
      ENDIF

!     ------------------------------------------------------------------
!*       6.    WRITE WORKFILE.
!              --------------

      IF (LIOGPP) THEN
        IMAXRECS=NDGEN-NDGSA+1
        IREADS=0
        CALL MIOBUFR(NIOGPP,NIOBFGP,ZDUM,ZDUM,NBLIOGP)
        CALL MIOSREC(NIOGPP,IREADS,0,IMAXRECS,0,0)
      ENDIF

      IF (.NOT.LMESSP) THEN
        DO JJPCT=NDGSA,NSLBR
          IF (NSLBCT(3,JJPCT).EQ.1) THEN
            IPCT=JJPCT
            IGL1=NSLBCT(1,IPCT)
            IGL2=NSLBCT(2,IPCT)
            IF(LLPOLE) THEN
              IGLST=MAX(0,IGL1)
              IGLEN=MIN(NDGL+1,IGL2)
            ELSE
              IGLST=MAX(1,IGL1)
              IGLEN=MIN(NDGL,IGL2)
            ENDIF
            IST=NCIST(IGLST)
            IEND=NCIEND(IGLEN)

!*       6.1   FILL BUFFER - USUAL CASE

            IF (KFILE.NE.6) THEN
              DO JROF=1,NPROMA
                DO JGP= 1,NGP
                  ZGPP(JROF,JGP)=0.
                ENDDO
              ENDDO
              IF (LSOLV) THEN
                DO JROF=1,NPROMA
                  ZGPP(JROF,MVVHV)=1.
                ENDDO
              ENDIF
              DO JF=1,IFIELD
                IROF=NSTABUF(IGLST)-1
                DO JGL =IGLST,IGLEN
                  DO JLON=0,NLOEN(JGL)+2
                    IROF=IROF+1
                    ZGPP(IROF,NFLDPTP(JF))=ZFIELD(NSTAGP(JGL)+JLON,JF)
                  ENDDO
                ENDDO
              ENDDO

!*       6.2   READ AND MODIFY BUFFER - KFILE=6

            ELSE
              CALL SC2RDG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,
     &                    GPPBUF,NLENGPPB,NSTAGPPB(IPCT),1,LIOGPP,
     &                    IST,IEND,NPCKFGP,NEXPBGP,ZGPP)
              IROF=NSTABUF(IGLST)-1
              DO JGL=IGLST,IGLEN
                DO JLON=0,NLOEN(JGL)+2
                  IROF=IROF+1
! VARSF : VFZ0F   g*surface roughness length
                  ZGPP(IROF,MVFZ0F  )=
     &                       ZFIELD(NSTAGP(JGL)+JLON,MVFZ0F  -MVARSF+1)
! VARSF : VFALBF  albedo
                  ZGPP(IROF,MVFALBF )=
     &                       ZFIELD(NSTAGP(JGL)+JLON,MVFALBF -MVARSF+1)
! VARSF : VFEMISF emissivity
                  ZGPP(IROF,MVFEMISF)=
     &                       ZFIELD(NSTAGP(JGL)+JLON,MVFEMISF-MVARSF+1)
! VARSF : VFVEG   fraction of vegetation
                  ZGPP(IROF,MVFVEG  )=
     &                       ZFIELD(NSTAGP(JGL)+JLON,MVFVEG  -MVARSF+1)
! VCLIV : VVRSMIN minimum surface resistance
                  ZGPP(IROF,MVVRSMIN)=
     &                       ZFIELD(NSTAGP(JGL)+JLON,MVVRSMIN-MVARSF+1)
! VCLIV : VVLAI   leaf area index
                  ZGPP(IROF,MVVLAI  )=
     &                       ZFIELD(NSTAGP(JGL)+JLON,MVVLAI  -MVARSF+1)
! VCLIV : VVZ0H   g*thermal roughness length
                  IF (NVCLIV.GE.8) ZGPP(IROF,MVVZ0H  )=
     &                       ZFIELD(NSTAGP(JGL)+JLON,MVVZ0H  -MVARSF+1)
                ENDDO
              ENDDO
            ENDIF

!*       6.3   WRITE RECORD

            CALL SC2WRG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,
     &                  GPPBUF,NLENGPPB,NSTAGPPB(IPCT),1,LIOGPP,
     &                  IST,IEND,NPCKFGP,NEXPBGP,ZGPP)

          ENDIF
        ENDDO
      ELSE
        DO JSTGLO=1,NGPTOT,NPROMA
          IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
          IST=1
          IPCT=NLATPBF(1)

!*       6.4   FILL BUFFER - USUAL CASE

          IF (KFILE.NE.6) THEN
            DO JROF=1,NPROMA
              DO JGP= 1,NGP
                ZGPP(JROF,JGP)=0.
              ENDDO
            ENDDO
            IF (LSOLV) THEN
              DO JROF=1,NPROMA
                ZGPP(JROF,MVVHV)=1.
              ENDDO
            ENDIF
            DO JF=1,IFIELD
              DO JL=1,IEND
                ZGPP(JL,NFLDPTP(JF))=ZFIELD(JSTGLO+JL-1,JF)
              ENDDO
            ENDDO

!*       6.5   READ AND MODIFY BUFFER - KFILE=6

          ELSE
            CALL SC2RDG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,
     &        GPPBUF,NLENGPPB,NSTAGPPB(IPCT),JSTGLO,LIOGPP,
     &        IST,IEND,NPCKFGP,NEXPBGP,ZGPP)
            DO JL=1,IEND
! VARSF : VFZ0F   g*surface roughness length
              ZGPP(JL,MVFZ0F  ) = ZFIELD(JSTGLO+JL-1,MVFZ0F  -MVARSF+1)
! VARSF : VFALBF  albedo
              ZGPP(JL,MVFALBF ) = ZFIELD(JSTGLO+JL-1,MVFALBF -MVARSF+1) 
! VARSF : VFEMISF emissivity
              ZGPP(JL,MVFEMISF) = ZFIELD(JSTGLO+JL-1,MVFEMISF-MVARSF+1) 
! VARSF : VFVEG   fraction of vegetation
              ZGPP(JL,MVFVEG  ) = ZFIELD(JSTGLO+JL-1,MVFVEG  -MVARSF+1)
! VCLIV : VVRSMIN minimum surface resistance
              ZGPP(JL,MVVRSMIN) = ZFIELD(JSTGLO+JL-1,MVVRSMIN-MVARSF+1) 
! VCLIV : VVLAI   leaf area index
              ZGPP(JL,MVVLAI  ) = ZFIELD(JSTGLO+JL-1,MVVLAI  -MVARSF+1) 
! VCLIV : VVZ0H   g*thermal roughness length
              IF (NVCLIV.GE.8)
     &          ZGPP(JL,MVVZ0H) = ZFIELD(JSTGLO+JL-1,MVVZ0H  -MVARSF+1) 
            ENDDO
          ENDIF

!*       6.6   WRITE RECORD

          CALL SC2WRG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,
     &      GPPBUF,NLENGPPB,NSTAGPPB(IPCT),JSTGLO,LIOGPP,
     &      IST,IEND,NPCKFGP,NEXPBGP,ZGPP)
        ENDDO
      ENDIF

!     ------------------------------------------------------------------
!*       7.    WRITE GRID-POINT FIELDS ON TRAJECTORY NIOGP5.
!              --------------------------------------------

      WRITE(NULOUT,'(A)') ' SUGRIDF: STATISTICS FOR ALL GPPBUF FIELDS'
      WRITE(NULOUT,'(A)') ' PROGNOSTIC VARIABLES'
      CALL GPNORM2(NGPP,1,NGP,NIOGPP,GPPBUF,NLENGPPB,
     &             NSTAGPPB,LIOGPP,NPCKFGP,NEXPBGP)
      WRITE(NULOUT,'(A)') ' VARSF'
      CALL GPNORM2(NVSF,MVARSF,NGP,NIOGPP,GPPBUF,NLENGPPB,
     &             NSTAGPPB,LIOGPP,NPCKFGP,NEXPBGP)
      IF (LSOLV) THEN
        WRITE(NULOUT,'(A)') ' VCLIV'
        CALL GPNORM2(NVCLIV,MVCLIV,NGP,NIOGPP,GPPBUF,NLENGPPB,
     s               NSTAGPPB,LIOGPP,NPCKFGP,NEXPBGP)
      ENDIF

      IF(LTRAJGG.AND.NG3D5.NE.0) THEN
        CALL RDWRGPP
      ENDIF

!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE SUGRIDF
