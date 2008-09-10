!     ######spl
        PROGRAM SXPOST
        
        USE MODD_IO_SURF_ASC
        USE MODD_SURF_PAR
        USE MODI_READ_SURF
        USE MODI_UNPACK_SAME_RANK
        USE MODI_GET_LUOUT
        USE MODE_POS_SURF
        
        IMPLICIT NONE        

        REAL, ALLOCATABLE, DIMENSION(:)   ::   ZLOC
        REAL, ALLOCATABLE, DIMENSION(:)   ::   ZWRK
        REAL, ALLOCATABLE, DIMENSION(:)   ::   XLON
        REAL, ALLOCATABLE, DIMENSION(:)   ::   XLAT
        INTEGER, ALLOCATABLE, DIMENSION(:)::   IWRK2
        CHARACTER(LEN=50)                 ::   YCOMMENT
        CHARACTER(LEN=16)                 ::   HREC
        CHARACTER(LEN=1)                  ::   PATCHFLAG
        CHARACTER(LEN=2)                  ::   YPAS,YLVL
        CHARACTER(LEN=10)                 ::   CGRID_TYPE
        LOGICAL                           ::   GFOUND
        LOGICAL                           ::   LINITS ! true if PGD has been run
        LOGICAL                           ::   LINITP ! true if PREP has been run
        LOGICAL                           ::   LGEO=.TRUE.  !

        INTEGER    ::   IRET
        INTEGER    ::   INI
        INTEGER    ::   INJ
        INTEGER    ::   IF, IC, IP
        INTEGER    ::   IFIELD, IWFIELD
        INTEGER    ::   IPATCH, JPATCH
        INTEGER    ::   IBEG, IEND

        !=====================================================================
        !*
        !** check if file exists
        !*
        !=====================================================================
        INQUIRE(FILE='SURFOUT.txt',EXIST=LINITS)
        INQUIRE(FILE='PREP.txt',   EXIST=LINITP)

        IF (.NOT. LINITP .AND. .NOT. LINITS) THEN
           WRITE(*,*)' NO INPUT FILE FOUND FOR SXPOST'
           WRITE(*,*)' YOU SHOULD AT LEAST RUN PGD! '
           STOP
        ENDIF

        CFILEIN = 'SURFOUT.txt'

        !=====================================================================
        !*
        !** get number of patches
        !*
        !=====================================================================
        CALL INIT_IO_SURF_n('ASCII ','NATURE','SURF  ','READ ')

           CALL READ_SURF('ASCII ','PATCH_NUMBER', IPATCH, IRET)

        CALL END_IO_SURF_n('ASCII ')

        !=====================================================================
        !*
        !** get domain size and read latitudes and longitudes 
        !*
        !=====================================================================
        CALL INIT_IO_SURF_n('ASCII ','FULL  ','SURF  ','READ ')

           CALL READ_SURF('ASCII ','DIM_FULL', INI, IRET)
           CALL READ_SURF('ASCII ','GRID_TYPE', CGRID_TYPE, IRET)

           OPEN(UNIT=45,FILE='SXPOST.nam',FORM='FORMATTED')
           READ(45,*)IFIELD

           ALLOCATE(XLON(INI))
           ALLOCATE(XLAT(INI))

           IF (CGRID_TYPE=='GAUSS     ') THEN
              CALL POSNAM(NUNIT,'FULL  '//' '//'LONGAUSS',GFOUND,NLUOUT)
           ELSE
              CALL POSNAM(NUNIT,'FULL  '//' '//'XLON',GFOUND,NLUOUT)
           ENDIF

           READ(NUNIT,FMT=*)
           READ(NUNIT,FMT='(A50)') YCOMMENT
           READ(NUNIT,FMT=*,ERR=100) XLON(:)

           IF (CGRID_TYPE=='GAUSS     ') THEN
              CALL POSNAM(NUNIT,'FULL  '//' '//'LATGAUSS',GFOUND,NLUOUT)
           ELSE
              CALL POSNAM(NUNIT,'FULL  '//' '//'XLAT',GFOUND,NLUOUT)
           ENDIF

           READ(NUNIT,FMT=*)
           READ(NUNIT,FMT='(A50)') YCOMMENT
           READ(NUNIT,FMT=*,ERR=100) XLAT(:)

           OPEN(UNIT=30,FILE='LONLAT.dat',FORM='FORMATTED')
           DO IP=1,INI
              WRITE(30,*)XLON(IP),XLAT(IP)
           ENDDO
                   

        CALL END_IO_SURF_n('ASCII ')

        IF (IFIELD==0) STOP

        !=====================================================================
        !*
        !** read 2d fields from SURFOUT.txt or PREP.txt if exists
        !*
        !=====================================================================
        IF (LINITP) CFILEIN = 'PREP.txt'

        CALL INIT_IO_SURF_n('ASCII ','FULL  ','SURF  ','READ ')

           IC=0

           DO IF=1,IFIELD

              READ(45,'(A1,1X,A6,1X,A16)')PATCHFLAG,CMASK,HREC

              IF (PATCHFLAG == '+') THEN
                 INJ = INI * IPATCH
              ELSE IF (PATCHFLAG == '-') THEN
                 INJ = INI
              ELSE
                 PRINT*,' '
                 PRINT*,' WRONG PATCHFLAG IN SXPOST.nam '
                 PRINT*,' USE + FOR PATCHED VARIABLES '
                 PRINT*,' USE - FOR UNPATCHED VARIABLES '
                 PRINT*,' '
                 PRINT*,' SYNTAX OF SXPOST.nam SHOULD LOOK: '
                 PRINT*,' '
                 PRINT*,'2 '
                 PRINT*,'- FULL   ZS  '
                 PRINT*,'+ NATURE TG1 '
                 PRINT*,' '
                 STOP
              ENDIF                      
              ALLOCATE(ZWRK(INJ))
                 
              IC=IC+1
              CALL POSNAM(NUNIT,CMASK//' '//HREC,GFOUND,NLUOUT)
              IF (.NOT.GFOUND) CALL ERR_STOP(HREC,CFILEIN,NLUOUT)
              READ(NUNIT,FMT=*)
              READ(NUNIT,FMT='(A50)') YCOMMENT
              READ(NUNIT,FMT=*,ERR=100) ZWRK(:)
              ALLOCATE(ZLOC(INJ))
              ZLOC(:)=ZWRK(:)
              WHERE(ZLOC(:)==999.)
                 ZLOC(:)=-999.
              ENDWHERE

              PRINT*,CMASK,' ',HREC,' ','MINVAL = ',MINVAL(ZWRK(:)),' MAXVAL = ',MAXVAL(ZLOC(:))
              DEALLOCATE(ZLOC)

              IWFIELD=1
              IF (PATCHFLAG == '+') THEN
                 DO JPATCH=1,IPATCH
                    WRITE(YPAS,'(I2)') JPATCH
                    YLVL=ADJUSTL(YPAS(:LEN_TRIM(YPAS)))
                    OPEN(UNIT=30,FILE=TRIM(HREC)//'_p'//TRIM(YLVL)//'.dat',FORM='FORMATTED')
                    IBEG=INI*(JPATCH-1)+1
                    IEND=INI*JPATCH
                    IF (LGEO) THEN
                       DO IP=1,INI
                          IF (ZWRK(IP)/=XUNDEF) THEN
                             WRITE(30,*)XLON(IP),XLAT(IP),ZWRK(IP)
                          ENDIF
                       ENDDO
                    ELSE
                       WRITE(30,*)INI
                       WRITE(30,'(60F16.8)')ZWRK(IBEG:IEND)
                    ENDIF
                    CLOSE(30)
                 ENDDO
              ELSE
                 OPEN(UNIT=30,FILE=TRIM(HREC)//'.dat',FORM='FORMATTED')
                 IF (LGEO) THEN
                    DO IP=1,INI
                       !IF (ZWRK(IP)/=XUNDEF) THEN
                          WRITE(30,*)XLON(IP),XLAT(IP),ZWRK(IP)
                       !ENDIF
                    ENDDO
                 ELSE
                    WRITE(30,*)INI
                    WRITE(30,'(60F16.8)')ZWRK(:)
                 ENDIF
                 CLOSE(30)
              ENDIF

              DEALLOCATE(ZWRK)
           ENDDO

        CALL END_IO_SURF_n('ASCII ')

        STOP
 100    WRITE(NLUOUT,*) ' '
        WRITE(NLUOUT,*) ' ERROR WHEN READING ARTICLE',HREC
        WRITE(NLUOUT,*) ' '

        CONTAINS

        SUBROUTINE ERR_STOP(HREC,CFILEIN,NLUOUT)
        CHARACTER(LEN=16)   ::   HREC
        CHARACTER(LEN=*)    ::   CFILEIN
        INTEGER             ::   NLUOUT
        WRITE(NLUOUT,*) ' '
        WRITE(NLUOUT,*) ' ARTICLE ',TRIM(HREC),' NOT FOUND IN FILE ', CFILEIN
        WRITE(NLUOUT,*) ' '
        WRITE(*,*) ' '
        WRITE(*,*) ' ARTICLE ',TRIM(HREC),' NOT FOUND IN FILE ', CFILEIN
        WRITE(*,*) ' '
        STOP
        RETURN
        END SUBROUTINE ERR_STOP

        END PROGRAM SXPOST
