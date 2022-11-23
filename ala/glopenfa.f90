SUBROUTINE glopenfa(klun,infile,geo,key,knrec,hnrec)

 !
 ! Ulf Andrae, SMHI, 2006-2017
 !

 USE glkind,           ONLY : jpim
 USE typez,            ONLY : geometry,grib_api_key,init_geo
 USE cadre,            ONLY : icad1,icad3,icad6,icad7,icad8, &
                              zcad2,zcad4,zcad5,saved_zcad4
 USE namelist_control, ONLY : printlev,use_saved_cadre

 IMPLICIT NONE

 INTEGER(KIND=jpim),    INTENT(IN   ) :: klun
 CHARACTER(LEN=*),      INTENT(IN   ) :: infile
 TYPE(geometry),        INTENT(INOUT) :: geo
 TYPE(grib_api_key),    INTENT(INOUT) :: key
 INTEGER(KIND=jpim),    INTENT(OUT  ) :: knrec
 INTEGER(KIND=jpim),    INTENT(OUT  ) :: hnrec

 ! Local
 INTEGER(KIND=jpim) :: iret,ilen,ipos
 CHARACTER(LEN=16) :: cname

 !---------------------------------------------------------------

 !
 !      Open LFI file and set diagnostics
 !

 hnrec = 0

 WRITE(6,'(1X,2A)')'Open:', TRIM(infile)

 CALL lfiouv(iret,klun,.true.,TRIM(infile),'OLD',.true.,.false.,0,1,knrec)

 ! 
 ! Set default header type
 ! See get_cadre for explanation
 !

 HEADER_LOOP : DO

   CALL lficas(iret,klun,cname,ilen,ipos,.FALSE.) !get next record name & length

   IF (ilen == 0) EXIT

   SELECT CASE (TRIM(cname))

   CASE('CADRE-DIMENSIONS')
      IF (ALLOCATED(icad1)) DEALLOCATE(icad1)
      ALLOCATE(icad1(ilen))
      CALL lfilas(iret,klun,cname,icad1,ilen)  !read it
      hnrec = hnrec + 1
   CASE('CADRE-FRANKSCHMI')
      IF (ALLOCATED(zcad2)) DEALLOCATE(zcad2)
      ALLOCATE(zcad2(ilen))
      CALL lfilas(iret,klun,cname,zcad2,ilen)  !read it
      hnrec = hnrec + 1
   CASE('CADRE-REDPOINPOL')
      IF (ALLOCATED(icad3)) DEALLOCATE(icad3)
      ALLOCATE(icad3(ilen))
      CALL lfilas(iret,klun,cname,icad3,ilen)  !read it
      hnrec = hnrec + 1
   CASE('CADRE-SINLATITUD')
      IF (ALLOCATED(zcad4)) DEALLOCATE(zcad4)
      ALLOCATE(zcad4(ilen))
      CALL lfilas(iret,klun,cname,zcad4,ilen)  !read it
      IF ( use_saved_cadre) THEN
         ALLOCATE(saved_zcad4(ilen))
         saved_zcad4(1:18) = zcad4(1:18) 
      ENDIF
      hnrec = hnrec + 1
   CASE('CADRE-FOCOHYBRID')
      IF (ALLOCATED(zcad5)) DEALLOCATE(zcad5)
      ALLOCATE(zcad5(ilen))
      CALL lfilas(iret,klun,cname,zcad5,ilen)  !read it
      hnrec = hnrec + 1
   CASE('ALD','CADRE.STANDARD.E','CADRE.CLIM','FULLPOS','Const.Clim.Surfa')
      IF (ALLOCATED(icad6)) DEALLOCATE(icad6)
      ALLOCATE(icad6(ilen))
      CALL lfilas(iret,klun,cname,icad6,ilen)  !read it
      hnrec = hnrec + 1
   CASE('ARP')
         WRITE(6,*)'Can not handle this file coming from ',TRIM(cname)
         CALL abort
   CASE('DATX-DES-DONNEES')
      IF (ALLOCATED(icad8)) DEALLOCATE(icad8)
      ALLOCATE(icad8(ilen))
      CALL lfilas(iret,klun,cname,icad8,ilen)  !read it
      hnrec = hnrec + 1
   CASE('DATE-DES-DONNEES')
      IF (ALLOCATED(icad7)) DEALLOCATE(icad7)
      ALLOCATE(icad7(ilen))
      CALL lfilas(iret,klun,cname,icad7,ilen)  !read it
      hnrec = hnrec + 1
   CASE DEFAULT
      CALL lficas(iret,klun,cname,ilen,ipos,.TRUE.) !get next record name & length
   END SELECT

 ENDDO HEADER_LOOP

 CALL init_geo(geo)
 CALL get_cadre(geo,key)
 CALL lfifer(iret,klun,' ')

 RETURN

END SUBROUTINE glopenfa
