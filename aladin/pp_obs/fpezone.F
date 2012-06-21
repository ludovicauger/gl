      SUBROUTINE FPEZONE(PCBUF,KLENBUF,KNUMFL,KDIMFL,KIO,KIOB,KBLIO,
     &  LDIO,KSTA,KPCK,KEXP,PBUFEZO,LDIOEZO,
     &  KIOEZO,KBLIOEZO,KPCKEZO,KEXPEZO,KLENEZOBUF,LDBIP)

      USE YOMCT0   , ONLY : LMESSP
      USE YOMMP    , ONLY : MYPROC
      USE YOMFPEZO , ONLY : NSTREFP, NFPEG, NFPEL, NFPROMEL
      USE YOMFPD   , ONLY : NFPD1, NLAT, NLON, NFPLUN, NFPGUN,
     &                      NFPLUX, NFPGUX
      USE YOMFPIOE, ONLY  : NIOBFFPE      
      USE YOMFPIOS, ONLY  : NFPXFLD
      USE YOMFPSC2 , ONLY : NFPTBSRL

#ifdef DOC       
! FPEZONE:  Calling routine for fpbiper

! **      Purpose:
!         --------
!           
!           
!           go from C+I zone to EZONE by biperiodicization          
!
!
!
!**      Interface.
!        ----------
!        *CALL* *FPEZONE(PCBUF,KLENBUF,KNUMFL,KDIMFL,
!     &  LDIO,KSTA,KPCK,KEXP,PBUFEZO,LDIOEZO,
!     &  KIOEZO,KBLIOEZO,KPCKEZO,KEXPEZO,KLENEZOBUF,LDBIP)

!        Explicit arguments :
!        PCBUF: C+I zone buffer
!        KLENBUF: length of PCBUF
!        KNUMFL:  number of fields in PCBUF
!        KDIMFL:  number of allocated fields in PCBUF
!        KIO,KIOB,KBLIO: I/O schem descriptors for C+I zone workfile
!        LDIO: I/O scheme switch for  for C+I zone workfile
!        KSTA:    starting address of rows in C+I zone buffer  
!        KPCK,KEXP: packing parameters in C+I zone buffer/workfile
!        PBUFEZO,LDIOEZO,
!        KIOEZO,KBLIOEZO,KPCKEZO,KEXPEZO,KLENEZOBUF: same as above, but
!                                                    for EZONE buffer/workfile
!        LDBIP: logical array: TRUE if the given field is to be biperiodicized
!
!        Implicit arguments :  see USE above
!        --------------------

!        Externals: EXTFPF, FPBIPER, INCFPEZO, SC2WRG
!        ---------
!     Author.
!     -------
!        G. Radnoti  

!     Modifications.
!     --------------
!        Original : 98-09-29
#endif 

      IMPLICIT LOGICAL(L)
      REAL PCBUF(KLENBUF)
      REAL PBUFEZO(KLENEZOBUF)
      INTEGER KSTA(NFPTBSRL)
      LOGICAL LDBIP(KNUMFL)
      
      INTEGER IFLSTAE(NSTREFP)
      INTEGER IFLDPTR(KDIMFL)
      REAL, ALLOCATABLE :: ZREAL(:,:) 
      REAL, ALLOCATABLE :: ZFIELDE(:,:)
      REAL, ALLOCATABLE :: ZFPE(:,:)
      REAL, ALLOCATABLE :: ZFIELDEG(:,:)

      INTERFACE
#include "sc2wrg.h"
      END INTERFACE

      IFIELDST=KNUMFL
      DO JF=1,IFIELDST
          IFLDPTR(JF)=JF
      ENDDO         
      IF (LMESSP) THEN
!Distribute fields among processors (field-by-field)
           IFLDSL=KNUMFL/NSTREFP
           IMOD=KNUMFL-(IFLDSL*NSTREFP)
           ISUM=0
           DO JPROC=1,NSTREFP
              IFLSTAE(JPROC)=ISUM+1
              ISUM=ISUM+IFLDSL+MIN(1,IMOD/JPROC)
           ENDDO
           IF (MYPROC.LT.NSTREFP) THEN
             IFLDSL=IFLSTAE(MYPROC+1)-IFLSTAE(MYPROC)
           ELSEIF (MYPROC.EQ.NSTREFP) THEN
             IFLDSL=KNUMFL-IFLSTAE(MYPROC)+1
           ELSE
             IFLDSL=0
           ENDIF
!Extraction of C+I zone of sorted fields
          ALLOCATE(ZREAL(NFPD1,IFLDSL))
          IBF=1
          IEF=IFIELDST
          INF=IFIELDST    
          CALL EXTFPF(INF,IFLDSL,KDIMFL,KIO,KIOB,KBLIO,LDIO,
     &      PCBUF,KLENBUF,KSTA,IFLDPTR,IBF,KPCK,KEXP,
     &      ZREAL,NFPD1,NSTREFP,.FALSE.)
          IF (MYPROC.LE.NSTREFP) THEN
!Biperiodicization
           DO JFIELD=1,IFLDSL 
            IFLD=IFLSTAE(MYPROC)+JFIELD-1
            IF (LDBIP(IFLSTAE(MYPROC)+JFIELD-1)) THEN       
                 CALL FPBIPER(NFPLUN,NFPLUX,NFPGUN,
     &           NFPGUX,NLON(1),NLAT(1),
     &           1,NFPD1,ZREAL(1,JFIELD),.TRUE.,.TRUE.)
            ENDIF
           ENDDO
           IF (NSTREFP.GT.1) THEN
              ALLOCATE(ZFIELDE(NFPEG,IFLDSL))
!        copy ezone to  matrice         
                     DO JFIELD=1,IFLDSL
                      IND1=1
                      IFLD=IFLSTAE(MYPROC)+JFIELD-1
                      DO JLAT=1,NLAT(1)
                       ISTART=1+NFPLUX*MIN(1,NFPGUX/JLAT)
                       DO JLON=ISTART,NLON(1)
                        IND=(JLAT-1)*NLON(1)+JLON
                        IF (LDBIP(IFLSTAE(MYPROC)+JFIELD-1)) THEN
                           ZFIELDE(IND1,JFIELD)=ZREAL(IND,JFIELD)
                        ELSE
                           ZFIELDE(IND1,JFIELD)=0.
                        ENDIF
                        IND1=IND1+1
                       ENDDO
                      ENDDO
                     ENDDO
              ALLOCATE(ZFIELDEG(NFPEL,KNUMFL))                
              CALL INCFPEZO(ZFIELDE,ZFIELDEG,IFLDSL,
     &         KNUMFL)
              DEALLOCATE(ZFIELDE)
           ELSE
              ALLOCATE(ZFIELDEG(NFPEL,KNUMFL))
              DO JFIELD=1,KNUMFL
                  IND1=1
                  DO JLAT=1,NLAT(1)
                   ISTART=1+NFPLUX*MIN(1,NFPGUX/JLAT)
                   DO JLON=ISTART,NLON(1)
                    IND=(JLAT-1)*NLON(1)+JLON
                    IF (LDBIP(IFLSTAE(MYPROC)+JFIELD-1)) THEN 
                      ZFIELDEG(IND1,JFIELD)=ZREAL(IND,JFIELD)
                    ELSE
                      ZFIELDEG(IND1,JFIELD)=0.
                    ENDIF 
                    IND1=IND1+1
                   ENDDO
                  ENDDO
             ENDDO  
           ENDIF
           ALLOCATE(ZFPE(NFPROMEL,KDIMFL))
           INUMSEG=(NFPEL-1)/NFPROMEL + 1              
           IF (LDIOEZO) THEN
             CALL ABOR1(' INCFPEZO: IO SCHEME NOT AVAILABLE WITH DM ')
           ENDIF       
           ILAST=MOD(NFPEL,NFPROMEL)
           IF (ILAST.EQ.0) ILAST=NFPROMEL
           ZFPE(:,:)=0.
           DO JSLBR=1,INUMSEG
            ISTARFPB=(JSLBR-1)* NFPROMEL*KDIMFL
            IFPCT=JSLBR
            IST=1
            IEND=(1-JSLBR/INUMSEG)*NFPROMEL + (JSLBR/INUMSEG) * ILAST
            IOFF=(JSLBR-1)*NFPROMEL
            DO JFLD=1,KNUMFL
              DO JFP=IST,IEND
               ZFPE(JFP,JFLD)=ZFIELDEG(IOFF+JFP,JFLD)  
              ENDDO
            ENDDO
            CALL SC2WRG(NFPROMEL,IFPCT,KDIMFL,KIOEZO,1,PBUFEZO,
     &       KLENEZOBUF,ISTARFPB,1,LDIOEZO,IST,
     &       IEND,KPCKEZO,KEXPEZO,ZFPE)
           ENDDO
           DEALLOCATE(ZFPE)
           DEALLOCATE(ZFIELDEG)          
          ENDIF
          DEALLOCATE(ZREAL)
      ELSE 
          IFLDSCH=NFPXFLD
          ICHUNKS=(IFIELDST-1)/IFLDSCH+1
          ALLOCATE(ZFIELDEG(NFPEL,KNUMFL))
          ALLOCATE(ZREAL(NFPD1,NFPXFLD))
! loop for NFPXFLD slices of fields (like in wrhfpsm) to save memory
          DO JCH=1,ICHUNKS
           IBF=(JCH-1)*IFLDSCH+1
           IEF=MIN(JCH*IFLDSCH,IFIELDST)
           INF=IEF-IBF+1        
! Extraction of C+I zone arrays
           CALL EXTFPF(INF,INF,KDIMFL,KIO,KIOB,KBLIO,LDIO,
     &     PCBUF,KLENBUF,KSTA,IFLDPTR,IBF,KPCK,KEXP,
     &     ZREAL,NFPD1,NSTREFP,.FALSE.)                          
            DO JFIELD=1,INF
              IF (LDBIP(IBF+JFIELD-1)) THEN        
! Biperiodicization
                  CALL FPBIPER(NFPLUN,NFPLUX,NFPGUN,
     &             NFPGUX,NLON(1),NLAT(1),
     &              1,NFPD1,ZREAL(1,JFIELD),.TRUE.,.TRUE.)
              ENDIF
            ENDDO          
            DO JFIELD=1,INF
                IND1=1
                DO JLAT=1,NLAT(1)
                 ISTART=1+NFPLUX*MIN(1,NFPGUX/JLAT)
                 DO JLON=ISTART,NLON(1)
                  IND=(JLAT-1)*NLON(1)+JLON
                  IF (LDBIP(IBF+JFIELD-1)) THEN
                    ZFIELDEG(IND1,IBF+JFIELD-1)=ZREAL(IND,JFIELD)
                  ELSE
                    ZFIELDEG(IND1,IBF+JFIELD-1)=0.
                  ENDIF
                  IND1=IND1+1
                 ENDDO
                ENDDO
            ENDDO                
          ENDDO
          DEALLOCATE(ZREAL)
          INUMSEG=(NFPEL-1)/NFPROMEL + 1              
          IF (LDIOEZO) THEN
           IF (LMESSP) THEN
             CALL ABOR1(' INCFPEZO: IO SCHEME NOT AVAILABLE WITH DM ')
           ENDIF
           IREADS=0
           CALL MIOBUFR(KIOEZO,NIOBFFPE,ZDUM,ZDUM,KBLIOEZO)
           CALL MIOSREC(KIOEZO,IREADS,0,INUMSEG,0,0)                
          ENDIF
          ILAST=MOD(NFPEL,NFPROMEL)
          IF (ILAST.EQ.0) ILAST=NFPROMEL
          ALLOCATE(ZFPE(NFPROMEL,KDIMFL))        
          ZFPE(:,:)=0.
          DO JSLBR=1,INUMSEG
           ISTARFPB=(JSLBR-1)* NFPROMEL*KDIMFL
           IFPCT=JSLBR
           IST=1
           IEND=(1-JSLBR/INUMSEG)*NFPROMEL + (JSLBR/INUMSEG) * ILAST
           IOFF=(JSLBR-1)*NFPROMEL
           DO JFLD=1,KNUMFL
             DO JFP=IST,IEND
              ZFPE(JFP,JFLD)=ZFIELDEG(IOFF+JFP,JFLD)  
             ENDDO
           ENDDO
           CALL SC2WRG(NFPROMEL,IFPCT,KDIMFL,KIOEZO,1,PBUFEZO,
     &      KLENEZOBUF,ISTARFPB,1,LDIOEZO,IST,IEND,KPCKEZO,KEXPEZO,ZFPE)
         ENDDO 
         DEALLOCATE(ZFPE)
         DEALLOCATE(ZFIELDEG)       
      ENDIF                              
      RETURN
      END
