      SUBROUTINE EXBIP(LDDYN,LDPHY,KDFLDPTR,KBF,KNF,KPFLDPTR,
     &   PREAL,KFLD,KSTROUT)

      USE YOMMP    , ONLY : MYPROC
      USE YOMDIM   , ONLY : NFPPHYB  ,NFPDYNB
      USE YOMFPD   , ONLY : NLAT     ,NLON     ,NFPSIZEG ,NFPLUN   ,
     &            NFPLUX   ,NFPGUN   ,NFPGUX   ,NFPD1
      USE YOMFPIOS , ONLY : NIOFPD   ,NBLIOFPD ,NIOBFFPD ,NPCKFFPD ,
     &            NEXPBFPD ,NIOFPP   ,NBLIOFPP ,NIOBFFPP ,NPCKFFPP ,
     &            NEXPBFPP ,NFPXFLD  ,LIOFPD   ,LIOFPP
      USE YOMFPIOE , ONLY : CIOFPE   ,NIOFPE   ,NBLIOFPE ,NIOBFFPE ,
     &               NPCKFFPE ,NEXPBFPE, LIOFPEZO, NIOFPED, NIOFPEP,
     &               NBLIOEDFP, NBLIOEPFP,CIOFPEP,CIOFPED

      USE YOMFP4   , ONLY : NPHYFPB  ,NCFUFPB  ,NXFUFPB
      USE YOMFP4L  , ONLY : NDYNFPL
      USE YOMFPEZO , ONLY : NSTREFP  ,NFPEL    ,NFPROMEL ,NFPEG    ,
     &                      EZOBUF

#ifdef DOC

!**** *EXBIP*  - Caller for EXTFPEZO, fusion of C+I with E zone 
!                

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------
!       *CALL* *EXBIP*

!        EXPLICIT ARGUMENTS
!        --------------------

!        IMPLICIT ARGUMENTS
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!      Calls EXTFPEZO 

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!       G. Radnoti 

!     MODIFICATIONS.
!     --------------
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

      REAL PREAL(NFPD1,KFLD)
      REAL ZAUX(NFPD1)
      INTEGER KDFLDPTR(NDYNFPL), KPFLDPTR(NPHYFPB+NCFUFPB+NXFUFPB)
      REAL,    ALLOCATABLE :: ZREALE(:,:)
      INTEGER, ALLOCATABLE :: ISTAGPE(:)

!     ------------------------------------------------------------------


          INUMSEG=(NFPEL-1)/NFPROMEL +1
          IF (.NOT.ALLOCATED(ISTAGPE)) 
     &     ALLOCATE(ISTAGPE(INUMSEG)) 
          IF (.NOT.ALLOCATED(ZREALE))
     &     ALLOCATE(ZREALE(NFPEG,KFLD))
          IF (LDDYN) THEN
            DO J=1,INUMSEG
             ISTAGPE(J)=(J-1)*NFPROMEL*NFPDYNB
            ENDDO
            ILEND=NFPDYNB*NFPROMEL*INUMSEG
            CALL EXTFPEZO(KNF,KFLD,NFPDYNB,NIOFPED,NIOBFFPE,NBLIOEDFP,
     &      LIOFPEZO,EZOBUF,ILEND,ISTAGPE,KDFLDPTR,KBF,
     &      NPCKFFPE,NEXPBFPE,ZREALE,NFPEG,KSTROUT,INUMSEG,.TRUE.)
          ELSEIF (LDPHY) THEN
            DO J=1,INUMSEG
             ISTAGPE(J)=(J-1)*NFPROMEL*NFPPHYB
            ENDDO
            ILENP=NFPPHYB*NFPROMEL*INUMSEG
            CALL EXTFPEZO(KNF,KFLD,NFPPHYB,NIOFPEP,NIOBFFPE,NBLIOEPFP,
     &      LIOFPEZO,EZOBUF,ILENP,ISTAGPE,KPFLDPTR,KBF,
     &      NPCKFFPE,NEXPBFPE,ZREALE,NFPEG,KSTROUT,INUMSEG,.TRUE.)
          ENDIF   
          IF (LDDYN.OR.LDPHY.AND.(MYPROC.LE.KSTROUT)) THEN
            DO JFIELD=1,KFLD
              IFPIO=MOD(JFIELD-1,KSTROUT)+1
              IF (IFPIO.EQ.MYPROC) THEN
                ISUM=0   
                ISUMCI=0
                ISUME=0
                DO JLAT=1,NLAT(1)
                 ISTART=1+NFPLUX*MIN(1,NFPGUX/JLAT)
                 DO JLON=1,ISTART-1 
                  ISUMCI=ISUMCI+1
                  ISUM=ISUM+1
                  ZAUX(ISUM)=PREAL(ISUMCI,JFIELD)
                 ENDDO
                 DO JLON=ISTART,NLON(1) 
                  ISUME=ISUME+1
                  ISUM=ISUM+1
                  ZAUX(ISUM)=ZREALE(ISUME,JFIELD)
                 ENDDO
                ENDDO
                PREAL(1:NFPD1,JFIELD)=ZAUX(1:NFPD1)
             ENDIF
            ENDDO
          ENDIF
        DEALLOCATE(ZREALE)
        DEALLOCATE(ISTAGPE)
      END SUBROUTINE EXBIP 
