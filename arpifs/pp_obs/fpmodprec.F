      SUBROUTINE FPMODPREC(KGP,KIOGP,KIOBFGP,KBLIOGP,LDIOGP,PGPBUF,
     &                     KLENGPB,KSTAGPB,KFLDPTP,KPCKF,KEXPB,KFLD)


      USE YOMCT0   , ONLY : NPROCA   ,NPROCB   ,LRPOLE   ,LELAM    ,
     &            LMESSP
      USE YOMDIM   , ONLY : NDGLG    ,NDGLL    ,NDGSUR   ,NDGSAG   ,
     &            NDGSAL   ,NDGENG   ,NDGENL   ,NDLON    ,NDGUNG   ,
     &            NDGUXG   ,NDLUNG   ,NDLUXG   ,NDGSAFPH ,NDGENFPH ,
     &            NPROMA   ,NGPBLKS
      USE YOMGEM   , ONLY : NLOENG   ,NSTAGP   ,NGPTOT   ,NGPTOTA
      USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NSLBR    ,NFPWIDE  ,
     &            NLATPBF
      USE YOMCST   , ONLY : RPI
      USE YOMMP    , ONLY : LSLSYNC  ,MYSETB   ,NSTA     ,NONL     ,
     &            NFPOFF   ,NFPEXT   ,NAFPB1   ,NFRSTLOFF,NPTRFLOFF

#ifdef DOC

!**** *FPMODPREC*  - MODIFY PRECIPITATION FIELDS FOR POST-PROCESSING

!     PURPOSE.
!     --------
!        To modify precipitation fields before horizontal post-processing : 
!        To avoid enlargement of the precipitation areas, input fields are 
!        transformed so that there are negative values at the points with
!        no precipitations. Output fields will be filtered after horizontal
!        interpolations.
!        This negative value is computed as the opposite of the maximum
!        value of the nearest points : 4 points if the grid is regular ; 
!        5 or 6 points is the grid is reduced.              
!        Poles rows are ignored in the post-processing.

!**   INTERFACE.
!     ----------
!       *CALL* *FPMODPREC*

!        EXPLICIT ARGUMENTS
!        --------------------
!        Variables KGP,KIOGP,KIOBFGP,KBLIOGP,LDIOGP,KPCKF,KEXPB,KFLD 
!         are DM-global.
!        Variables PGPBUF,KLENGPB,KSTAGPB,KFLDPTP are DM-local.

!        INPUT:
!        KGP       - number of fields to modify
!        KIOGP     - MIO file reference number
!        KIOBFGP   - number of buffers for IO
!        KBLIOGP   - buffer length for IO
!        LDIOGP    - .TRUE. for real IO
!        KLENGPB   - length of memory buffer
!        KSTAGPB   - start adresses in memory buffer
!        KFLDPTP   - array of field pointers for extraction
!        KPCKF     - packing factor
!        KEXPB     - number of bits used for exponent when packing
!        KFLD      - number of fields in array/workfile

!        INPUT/OUTPUT:
!        PGPBUF    - memory buffer (used in case of no real IO)

!        IMPLICIT ARGUMENTS
!        --------------------
!        See #include below.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!      * Calls:
!      SC2RDG,SC2WRG if DM, EXTGPF,INCGPF if not DM.
!      FPADD3P,FPWRIT,FPREAD,FPEXTPOL if DM, EXTMERB,EXTPOLB,INIPEX if not DM.
!      FPSCAW2,FPOLIS.
!      * Is called by FPMODCFU and FPMODXFU.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 96-08-06
!        K. YESSAD (APRIL 1997): parallelisation of FULL-POS.
!        R. El Khatib 98-01-12 : Fullpos Aladin DM
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

      PARAMETER(JPMAXFL=4)

!     DUMMY:
      INTEGER,INTENT(IN)     :: KGP,KIOGP,KIOBFGP,KBLIOGP,KLENGPB,KEXPB
      INTEGER,INTENT(IN)     :: KFLD, KPCKF
      INTEGER,INTENT(IN)     :: KFLDPTP(KFLD),KSTAGPB(NDGSAG:NDGENG)
      LOGICAL,INTENT(IN)     :: LDIOGP
      REAL   ,INTENT(INOUT)  :: PGPBUF(KLENGPB)

!     LOCAL:
      INTEGER ILA1(NGPTOT)
      INTEGER ILONN(NGPTOT)
      INTEGER ILON(NGPTOT)
      INTEGER ILOS(NGPTOT)
      REAL ZLON(NGPTOT)
      REAL ZDLONN(NGPTOT)
      REAL ZDLOS(NGPTOT)
      REAL,ALLOCATABLE :: ZGPP(:,:)
      REAL,ALLOCATABLE :: ZDATAI(:,:,:)
      REAL,ALLOCATABLE :: ZDATAI2(:,:,:)
      REAL,ALLOCATABLE :: ZDATAO(:,:)
      REAL ZPARFP1(JPMAXFL)
      INTEGER,ALLOCATABLE :: IL0(:,:)
      INTEGER,ALLOCATABLE :: ISTALAT(:)
      INTEGER,ALLOCATABLE :: IIBUFP(:)
      REAL,ALLOCATABLE :: ZREAL(:,:)

      INTERFACE
#include "extgpf.h"
#include "sc2rdg.h"
#include "sc2wrg.h"
      END INTERFACE            
!     ------------------------------------------------------------------

!*       1. INITIALISE ARRAYS ILA1,ILONN,ILON,ILOS,ZLON,ZDLONN,ZDLOS.
!           ---------------------------------------------------------

!        1.1: ILA1,ILON,ZLON.

      IF (LMESSP) THEN
        IF (LELAM) THEN
!         C+I only controlled by the loop below
          IGPTOT=NGPTOTA
        ELSE
          IGPTOT=NGPTOT
        ENDIF
        DO JGL=1,NDGLL
          IGLGLO=JGL+NFRSTLOFF
          IROF=NSTAGP(JGL)-1
          DO JLON=NSTA(NPTRFLOFF+JGL,MYSETB),NSTA(NPTRFLOFF+JGL,
     &     MYSETB)+NONL(NPTRFLOFF+JGL,MYSETB)-1
            IROF=IROF+1
            ILA1(IROF)=JGL
            ILON(IROF)=JLON-1
            ZLON(IROF)=(REAL(JLON-1)*2.*RPI)/REAL(NLOENG(IGLGLO))
          ENDDO
        ENDDO
      ELSE
        IGPTOT=NGPTOT
        IROF=0
        DO JGL=1,NDGLG
          DO JLON=1,NLOENG(JGL)
            IROF=IROF+1
            ILA1(IROF)=JGL
            ILON(IROF)=JLON-1
            ZLON(IROF)=(REAL(JLON-1)*2.*RPI)/REAL(NLOENG(JGL))
          ENDDO
        ENDDO
      ENDIF

!        1.2: ILONN,ZDLONN,ILOS,ZDLOS.

      IF (LRPOLE) THEN

!        Latitudes of points 5,1,3 are not always contiguous,
!        their DM-global number is never 0 or NDGLG+1.

        DO JROF=1,IGPTOT

!          * Latitude of point 1:
          ILA1G=ILA1(JROF)+NFRSTLOFF
!          * Latitude of point 5:
          ILAG  =ILA1G-1
!          * Substract 1 to ILAG if ILAG=0:
          ILAG  =ILAG-MAX(0,1-ABS(ILAG))
!          * Latitude of point 3:
          ILA2G =ILA1G+1
!          * Add 1 to ILA2G if ILA2G=NDGLG+1:
          ILA2G =ILA2G+MAX(0,1-ABS(ILA2G-(NDGLG+1)))

          ZLOO=MOD(ZLON(JROF),2.*RPI)

          ZLO =ZLOO*(REAL(NLOENG(ILAG))/(2.*RPI))
          ILO =INT(ZLO)
          ZDLO=ZLO-REAL(ILO)
          ILONN(JROF)=ILO
          ZDLONN(JROF)=ZDLO

          ZLO2 =ZLOO*(REAL(NLOENG(ILA2G))/(2.*RPI))
          ILO2 =INT(ZLO2)
          ZDLO2=ZLO2-REAL(ILO2)
          ILOS(JROF)=ILO2
          ZDLOS(JROF)=ZDLO2

        ENDDO

      ELSE

!        Latitudes of points 5,1,3 are always contiguous.

        DO JROF=1,IGPTOT

          ILA1G=ILA1(JROF)+NFRSTLOFF
          ILAG =MIN(MAX(ILA1G-1,NDGUNG),NDGUXG)
          ILA2G=MIN(MAX(ILA1G+1,NDGUNG),NDGUXG)

          ZLOO=MOD(ZLON(JROF),2.*RPI)

          ZLO =ZLOO*(REAL(NLOENG(ILAG))/(2.*RPI))
          ILO =INT(ZLO)
          ZDLO=ZLO-REAL(ILO)
          ILONN(JROF)=ILO
          ZDLONN(JROF)=ZDLO

          ZLO2 =ZLOO*(REAL(NLOENG(ILA2G))/(2.*RPI))
          ILO2 =INT(ZLO2)
          ZDLO2=ZLO2-REAL(ILO2)
          ILOS(JROF)=ILO2
          ZDLOS(JROF)=ZDLO2

        ENDDO

      ENDIF
!     ------------------------------------------------------------------

!*       2. FIELD MODIFICATION.
!           -------------------

      LLPOLE=.FALSE.

      IF (LMESSP) THEN

!        2.1: DISTRIBUTED MEMORY.

        IFPB1=NGPBLKS
        ALLOCATE(ISTALAT(NDGSAFPH:NDGENFPH))
        DO JGLLOC=NDGSAFPH,NDGENFPH
          ISTALAT(JGLLOC)=NFPOFF(JGLLOC)
        ENDDO
        ALLOCATE(IIBUFP(NDGSAFPH:NDGENFPH))
!       IIBUFP not used if LMESSP=.T.
!       Allocation for safety because sent to subroutine FPSCAW2

        IFIELDST=KGP
        IFLDSCH=JPMAXFL
        ICHUNKS=(IFIELDST-1)/IFLDSCH+1

        DO JCH=1,ICHUNKS

          IBF=(JCH-1)*IFLDSCH+1
          IEF=MIN(JCH*IFLDSCH,IFIELDST)
          INF=IEF-IBF+1

!          *** Extraction by SC2RDG, then transfer data in a buffer ZDATAI.

          ALLOCATE(ZDATAI(NPROMA,INF,IFPB1))

          DO JKGLO=1,NGPTOT,NPROMA

            ALLOCATE(ZGPP(NPROMA,KFLD))

            IBL=(JKGLO-1)/NPROMA+1
            IST=1
            IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
            IPCT=NLATPBF(1)

            IF (LDIOGP) CALL ABOR1
     &       (' FPMODPREC : IO SCHEME NOT AVAILABLE WITH DM ')

            CALL SC2RDG(NPROMA,IPCT,KFLD,KIOGP,NDGSAL,
     &       PGPBUF,KLENGPB,KSTAGPB(IPCT)+(JKGLO-IST)*KFLD,LDIOGP,
     &       IST,IEND,KPCKF,KEXPB,ZGPP)

            DO JF=1,INF
              DO JROF=IST,IEND
                ZDATAI(JROF,JF,IBL)=ZGPP(JROF,KFLDPTP(JF+IBF-1))
              ENDDO
              ZPARFP1(JF)=1.
            ENDDO

            DEALLOCATE(ZGPP)

          ENDDO          

!          *** Complete buffer for extra-longitudes and transfer data in a 
!              buffer ZDATAI2 (call to FPADD3P), compute halo (call to FPREAD 
!              and FPWRIT) and extra-polar latitudes (call to FPEXTPOL).

          ALLOCATE(ZDATAI2(NAFPB1,INF,1))

          CALL FPADD3P(INF,ZDATAI,ZDATAI2)

          DO JROC=1,NPROCA*NPROCB
            CALL FPWRIT(JROC,INF,ZDATAI2)
            IF (LSLSYNC) CALL FPREAD(JROC,INF,ZDATAI2)
          ENDDO

          IF (.NOT.LSLSYNC) THEN
            DO JROC=1,NPROCA*NPROCB
              CALL FPREAD(JROC,INF,ZDATAI2)
            ENDDO
          ENDIF

          CALL FPEXTPOL(INF,ZDATAI2,ZPARFP1)

          DEALLOCATE(ZDATAI)

!          *** Compute IL0 (call to FPSCAW2), do modification (call to FPOLIS).
!              Choice has been made to treat all the IGPTOT points at the
!              same time. A writing under a loop on JKGLO treating packets of
!              NPROMA points is possible but with simultaneous allocation of
!              ZDATAI2 and ZGPP. 

          ALLOCATE(IL0(NGPTOT,0:2))
          ALLOCATE(ZDATAO(NGPTOT,INF))
          ZDATAO(1:NGPTOT,1:INF)=0. 

          IDIM1N=1-NDLON
          IDIM1X=NDLON+NDLON
          IDIM2N=NDGSAL-NFPWIDE
          IDIM2X=NDGENL+NFPWIDE

          CALL FPSCAW2(LRPOLE,LLPOLE,NDGLG,NFRSTLOFF,
     &     LMESSP,NAFPB1,NGPTOT,1,IGPTOT,NDGSAFPH,NDGENFPH,
     &     IDIM1N,IDIM1X,IDIM2N,IDIM2X,
     &     NDLUNG,NDLUXG,NDGUNG,NDGUXG,
     &     INF,ISTALAT,NFPEXT,IIBUFP,
     &     ILONN,ILON,ILOS,ILA1,IL0)

          DO JF=1,INF

            IADD=NAFPB1*(JF-1)
            IPKTBUF=1
            CALL FPOLIS(JF,IADD,NAFPB1,1,IGPTOT,ZDATAO,ZDLONN,ZDLOS,
     &       ZDATAI2,IL0,INF,NGPTOT,INF,IPKTBUF)

          ENDDO

          DEALLOCATE(IL0)
          DEALLOCATE(ZDATAI2)

!          *** Store modified field ZDATAO in ZGPP
!              then save ZGPP-data by SC2WRG.

          DO JKGLO=1,NGPTOT,NPROMA

            ALLOCATE(ZGPP(NPROMA,KFLD))

            IST=1
            IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
            IPCT=NLATPBF(1)

            CALL SC2RDG(NPROMA,IPCT,KFLD,KIOGP,NDGSAL,
     &       PGPBUF,KLENGPB,KSTAGPB(IPCT)+(JKGLO-IST)*KFLD,LDIOGP,
     &       IST,IEND,KPCKF,KEXPB,ZGPP)

            DO JF=1,INF
              DO JROF=IST,IEND
                ZGPP(JROF,KFLDPTP(JF+IBF-1))=ZDATAO(JKGLO-1+JROF,JF)
              ENDDO
            ENDDO

            CALL SC2WRG(NPROMA,IPCT,KFLD,KIOGP,NDGSAL,
     &       PGPBUF,KLENGPB,KSTAGPB(IPCT)+(JKGLO-IST)*KFLD,LDIOGP,
     &       IST,IEND,KPCKF,KEXPB,ZGPP)

            DEALLOCATE(ZGPP)

          ENDDO

          DEALLOCATE(ZDATAO)

        ENDDO


      ELSE

!        2.2: NOT DISTRIBUTED MEMORY.

        IFPB1=NSLBR+1-NDGSAG
        ALLOCATE(ISTALAT(NDGSAG:NDGENG))
        DO JGL=NDGSAG,NDGENG
          ISTALAT(JGL)=NSTABUF(JGL)
        ENDDO
        ALLOCATE(IIBUFP(NDGSAG:NDGENG))
        DO JSLBR=NDGSAG,NSLBR
          ISTROW =NSLBCT(1,JSLBR)
          IENDROW=NSLBCT(2,JSLBR)
          DO JGL=ISTROW,IENDROW
            IIBUFP(JGL)=JSLBR+1-NDGSAG
          ENDDO
        ENDDO

        IFIELDST=KGP
        IFLDSCH=JPMAXFL
        ICHUNKS=(IFIELDST-1)/IFLDSCH+1

        DO JCH=1,ICHUNKS

          IBF=(JCH-1)*IFLDSCH+1
          IEF=MIN(JCH*IFLDSCH,IFIELDST)
          INF=IEF-IBF+1

!          *** Extraction by EXTGPF, then transfer data in a buffer ZDATAI.

          ALLOCATE(ZREAL(NDLON*(NDGLG+2),INF))

          CALL EXTGPF(INF,KFLD,KIOGP,KIOBFGP,KBLIOGP,LDIOGP,PGPBUF,
     &     KLENGPB,KSTAGPB,KFLDPTP,IBF,KPCKF,KEXPB,ZREAL)

          ALLOCATE(ZDATAI(NPROMA,INF,IFPB1))

          IF (LELAM) THEN
            ILATN=1
            ILATX=NDGLG
            INCR =0
            INCR2=0
          ELSE
            IF (LRPOLE) THEN
              ILATN=0
              ILATX=NDGLG+1
              INCR=0
              INCR2=1
            ELSE
              ILATN=1
              ILATX=NDGLG
              IF (NDGSUR.GT.0) THEN
                INCR=NLOENG(0)
              ELSE
                INCR=NLOENG(1)
              ENDIF
              INCR2=0
            ENDIF
          ENDIF

          DO JF=1,INF

            IROF=INCR
            DO JSLBR=NDGSAG,NSLBR

              ISTROW =MAX(ILATN,NSLBCT(1,JSLBR))
              IENDROW=MIN(ILATX,NSLBCT(2,JSLBR))
              DO JGL=ISTROW,IENDROW
                DO JLON=1,NLOENG(JGL)
                  IROF=IROF+1
                  ZDATAI(NSTABUF(JGL)+JLON,JF,JSLBR+1-NDGSAG)=
     &             ZREAL(IROF,JF)
                ENDDO
              ENDDO

            ENDDO 

            ZPARFP1(JF)=1.

          ENDDO

!          *** Extra-latitudes and extra-polar extensions.

          DO JSLBR=NDGSAG,NSLBR
            ISTROW =MAX(ILATN,NSLBCT(1,JSLBR))
            IENDROW=MIN(ILATX,NSLBCT(2,JSLBR))
            CALL EXTMERB(ISTROW,IENDROW,NPROMA,INF,NDGSAG,NDGENG,
     &       NSTABUF,NLOENG,ZDATAI(1,1,JSLBR+1-NDGSAG))
          ENDDO

          DO JGL=1,NDGSUR-INCR2

            CALL INIPEX(JGL,LRPOLE,NDGLG,NDGSUR,IX,IY)

            IF(IX.NE.-999)THEN

              IB1=IIBUFP(IX)
              IB1Y=IIBUFP(IY)
              CALL EXTPOLB(IX,IY,NPROMA,INF,NSTABUF,NLOENG(IX),
     &         ZDATAI(1,1,IB1),ZDATAI(1,1,IB1Y),ZPARFP1)
              CALL EXTMERB(IY,IY,NPROMA,INF,NDGSAG,NDGENG,
     &         NSTABUF,NLOENG,ZDATAI(1,1,IB1Y))

            ENDIF

          ENDDO

          DO JGL=NDGLG+1-NDGSUR+INCR2,NDGLG

            CALL INIPEX(JGL,LRPOLE,NDGLG,NDGSUR,IX,IY)

            IF(IX.NE.-999)THEN

              IB1=IIBUFP(IX)
              IB1Y=IIBUFP(IY)
              CALL EXTPOLB(IX,IY,NPROMA,INF,NSTABUF,NLOENG(IX),
     &         ZDATAI(1,1,IB1),ZDATAI(1,1,IB1Y),ZPARFP1)
              CALL EXTMERB(IY,IY,NPROMA,INF,NDGSAG,NDGENG,
     &         NSTABUF,NLOENG,ZDATAI(1,1,IB1Y))

            ENDIF

          ENDDO

!          *** Compute IL0 (call to FPSCAW2), then modify field ZDATAI
!              and put modified field in ZDATAO (call to FPOLIS).

          ALLOCATE(IL0(NGPTOT,0:2))
          ALLOCATE(ZDATAO(NGPTOT,INF))
          ZDATAO(1:NGPTOT,1:INF)=0. 

          IDIM1N=0
          IDIM1X=NDLON+2
          IDIM2N=NDGSAG
          IDIM2X=NDGENG

          CALL FPSCAW2(LRPOLE,LLPOLE,NDGLG,NFRSTLOFF,
     &     LMESSP,NPROMA,NGPTOT,1,IGPTOT,NDGSAG,NDGENG,
     &     IDIM1N,IDIM1X,IDIM2N,IDIM2X,
     &     NDLUNG,NDLUXG,NDGUNG,NDGUXG,
     &     INF,ISTALAT,NFPEXT,IIBUFP,
     &     ILONN,ILON,ILOS,ILA1,IL0)

          DO JF=1,INF

            IADD=NPROMA*(JF-1)
            IPKTBUF=NSLBR-NDGSAG+1
            CALL FPOLIS(JF,IADD,NPROMA,1,IGPTOT,ZDATAO,ZDLONN,ZDLOS,
     &       ZDATAI,IL0,INF,NGPTOT,INF,IPKTBUF)

          ENDDO

          DEALLOCATE(IL0)
          DEALLOCATE(ZDATAI)

!          *** Store modified field ZDATAO in ZREAL
!              then save ZREAL-data by INCGPF.

          DO JF=1,INF

            DO JGPTOT=1,NGPTOT
              ZREAL(JGPTOT+INCR,JF)=ZDATAO(JGPTOT,JF)
            ENDDO

          ENDDO

          DEALLOCATE(ZDATAO)

          CALL INCGPF(INF,KFLD,KIOGP,KIOBFGP,KBLIOGP,LDIOGP,PGPBUF,
     &     KLENGPB,KSTAGPB,KFLDPTP,IBF,KPCKF,KEXPB,ZREAL)

          DEALLOCATE(ZREAL)

        ENDDO

      ENDIF

      DEALLOCATE(ISTALAT)
      DEALLOCATE(IIBUFP)
!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE FPMODPREC
