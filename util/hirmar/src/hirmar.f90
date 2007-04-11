      program hirmar

!     filters a hirlam GRIB file to a MARS acceptable GRIB file
!     optionally also creates a script that archives the fields in ECMWF MARS.

!     Per Kållberg,  SMHI 27 February 2007.

      implicit none

      integer jpgrib,jpfld,jpis1,jpis,jprs,jksf
      parameter (jpgrib=200000,jpfld=400000,jpis=1024,jprs=512,jksf=20)
   
      character*  2 mars_class,mars_type,mars_stream
      character*  4 mars_exp
      character* 32 mars_database
      character* 96 in_dir,ut_dir,infile,filin,filplev,filsurf(jksf),filmlev
      character*192 ppartab,plevtab,mpartab
      character*384 partab(jksf+2)

      integer j,outlen,record,nrec,iret,leng,lenp,luin,luplev,lusurf(jksf),lu105,lumlev,word,npts
      integer num_plev,num_surf(jksf),num_mlev,num_105,nmlev,marcla,martyp,marstr,plev_1,ppar_1,mpar_1
      integer isec0(2),isec1(jpis),isec2(jpis),isec3(2),isec4(jpis)
      integer ksec0(2),ksec1(jpis),ksec2(jpis),ksec3(2),ksec4(jpis)
      integer ngrib,grib(jpgrib),kind(jksf),kpind,klind,kmind,ind1,ind2,ind3,nklev,k,klev(jksf)

      logical print,pressure_levels,model_levels,surface_levels,create_archive_script

      real psec2(jprs),rsec2(jprs),ssec2(jprs),psec3(2),rsec3(2),field(jpfld), &
           max,mean,min,alev(200),blev(200)

      data print/.false./,plev_1/-9999/,ppar_1/-9999/,mpar_1/-9999/
      data pressure_levels/.false./,model_levels/.false./,surface_levels/.false./

!     klev contains the different 'levels' (e.g. tiles) used for HIRLAMs surface fields
      data klev/000,002,010,702,801,802,803,804,805,901,902,903,904,905,951,952,953,954,955,998/

      namelist/namin/in_dir,infile,ut_dir,create_archive_script, &
                     mars_database,mars_exp,mars_class,mars_type,mars_stream,print,nklev


!     Set namelist defaults
      in_dir = '.'
      ut_dir = '.'

      create_archive_script = .TRUE.

      mars_database = 'marsdev'
      mars_exp      = 'himar'
      mars_class    = 'se'
      mars_type     = 'fc'
      mars_stream   = 'da'

      nklev =jksf

      leng =jpgrib
      lenp =1

      read (5,namin)
      if(print)write(6,namin)


      do k=1,jksf+2
         do j=1,384
            partab(k)(j:j)='#'
         enddo
      enddo
      do j=1,192
         plevtab(j:j)='#'
         ppartab(j:j)='#'
         mpartab(j:j)='#'
      enddo

      ind1=index(in_dir,'  ')
      ind2=index(infile,'  ')
      write(filin,'(3a)')in_dir(1:ind1-1),'/',infile(1:ind2-1)
      ind3=index(filin,'  ')
      call pbopen(luin,filin,'r',iret)
      if(iret.ne.0)then
         write(6,'(2a)')filin(1:ind3-1),' could not be opened'
         write(6,'(a,i6)')'iret code=',iret
         call abort
      else
         write(6,'(2a)')'opened HIRLAM file: ',filin(1:ind3-1)
      endif
      
!     generate output 'source'-files for the MARS archiving
!     one for model levels, one for pressure levels and nklev (now 20) for surface/tile levels
      ind1=index(ut_dir,'  ')
      write(filplev,'(3a)')ut_dir(1:ind1-1),'/plev_100_',infile(1:ind2-1)
      call pbopen(luplev,filplev,'w',iret)
      ind3=index(filplev,'  ')
      if(iret.ne.0)then
         write(6,'(a)')filplev(1:ind3-1),' could not be opened'
         write(6,'(a,i6)')'iret code=',iret
         call abort
      else
         if(print)write(6,'(2a)')filplev(1:ind3-1),' opened'
      endif
     
      do k=1,nklev
         write(filsurf(k),'(2a,i3.3,2a)')ut_dir(1:ind1-1),'/surf_',klev(k),'_',infile(1:ind2-1)
         call pbopen(lusurf(k),filsurf(k),'w',iret)
         ind3=index(filsurf(k),'  ')
         if(iret.ne.0)then
            write(6,'(2a)')filsurf(k)(1:ind3-1),' could not be opened'
            write(6,'(a,i6)')'iret code=',iret
            call abort
         else
            if(print)write(6,'(2a)')filsurf(k)(1:ind3-1),' opened'
         endif
      enddo
     
      write(filmlev,'(3a)')ut_dir(1:ind1-1),'/mlev_109_',infile(1:ind2-1)
      call pbopen(lumlev,filmlev,'w',iret)
      ind3=index(filmlev,'  ')
      if(iret.ne.0)then
         write(6,'(2a)')filmlev(1:ind3-1),' could not be opened'
         write(6,'(a,i6)')'iret code=',iret
         call abort
      else
         if(print)write(6,'(2a)')filmlev(1:ind3-1),' opened'
      endif

!     optionaly create a MARS Archive script that can be launched directly 
!     after the execution of this program
      if(create_archive_script)then
        open(89,file='archiving_script.ksh')
        write(6,'(a)')'archiving_script.ksh will be created.'
      endif

      record=0
      nrec=0
      num_plev=0
      do k=1,nklev
      num_surf(k)=0
      kind(k)=1
      enddo
      klind=1
      kpind=1
      kmind=1
      num_105 =0
      num_mlev=0
    1 continue

      record=record+1
      if(print)write(6,'(//,a,i3.3)')'next input record in is #',record
      call pbgrib(luin,grib,jpgrib*4,outlen,iret)

      if(iret.eq.-1)then
         if(print)write(6,'(a)')'no more input records. go to the finish.'
         go to 2
      else if(iret.ne.0)then
         write(6,'(a,i6,a,i3)')'pbgrib failed in record=',record,' error code=',iret
         write(6,'(a)')'call abort.'
         call abort
      endif

!     empty input GRIB sections before unpacking
      do j=1,jpis
         isec1(j)=0
         isec2(j)=0
         isec4(j)=0
      enddo
      do j=1,jprs
         psec2(j)=0.
      enddo

!     unpack
      call grsvck(0)
      lenp=jpfld
      leng=jpgrib
      call gribex(isec0,isec1,isec2,psec2,isec3,psec3,isec4,field,lenp,grib,leng,word,'D',iret)
      if(iret.gt.0)then
         write(6,'(a,i6,a,i3)')'gribex D failed in record=',record,' error code=',iret
         write(6,'(a)')'call abort'
         call abort
      endif

      if(isec1(06).eq.254)then
!        this is the A&B record
         nmlev=isec2(12)/2
         if(print)then
            write(6,'(a,i4)')'this is the A&B record. number of model levels=nmlev=',nmlev
            write(6,'(a,i4)')'input isec0 for record',record
            write(6,'(10i8)')(isec0(j),j=1,12)
            write(6,'(a,i4)')'input isec1 for record',record
            write(6,'(10i8)')(isec1(j),j=1,24)
            write(6,'(a,i4)')'input isec2 for record',record
            write(6,'(10i8)')(isec2(j),j=1,22)
            write(6,'(a,10g12.4)')' input psec2(1:10):',(psec2(j),j=1,10)  
            write(6,'(2g12.4)')(psec2(j),j=11,10+nmlev*2,2)
         endif

!        save this psec2. it will be copied into every model level field
         do j=1,10+nmlev*2
            ssec2(j)=psec2(j)
         enddo

         if(print)then
!           expand A and B and print them
            do j=1,nmlev
               alev(j)=psec2(10+2*j-1)
               blev(j)=psec2(10+2*j  )      
               write(6,'(i4,2g14.6,f12.1)')j,alev(j),blev(j),(alev(j)+blev(j)*101325.)*0.01
            enddo
         endif
         go to 1            !  nothing more to be done here. This record is not going to MARS

      else
         nrec=nrec+1
         npts=isec4(1)
         if(print)then
            call mamemi(field,npts,max,mean,min)
            write(6,'(/,a,i3.3,2x,14i4,a,2g12.4)')'#',record,isec1(01),isec1(02),isec1(06),isec1(07), &
                   isec1(08),isec1(10),isec1(11),isec1(12),isec1(13),isec1(15),isec1(16),isec1(17), &
                   isec1(21),isec1(24),'    min/max:',min,max
         endif
!         if(print)then
!            write(6,'(a,i4)')'input isec1 for record',record
!            write(6,'(10i8)')(isec1(j),j=1,24)
!            write(6,'(a,i4)')'input isec2 for record',record
!            write(6,'(10i8)')(isec2(j),j=1,22)
!            write(6,'(a,10g12.4)')' input psec2(1:10):',(psec2(j),j=1,10)  
!         endif
      endif

!     copy input sections isec/psec to output ksec/rsec 
      do j=1,jpis
         ksec1(j)=isec1(j)
         ksec2(j)=isec2(j)
         ksec4(j)=isec4(j)
      enddo
      do j=1,jprs
         rsec2(j)=psec2(j)
      enddo
            
!     for model level fields, add A&B from ssec2 to rsec2. 
      if(ksec1( 7).eq.109)then
!        ksec2(12) should contain the total 'Number of vertical coordinate parameters'
         ksec2(12)=2*nmlev
         do j=1,nmlev*2
            rsec2(10+j)=ssec2(10+j)
         enddo
      else	 
!        set number of vertical coordinate parameters to zero for non-109 fields      
         ksec2(12)=0
      endif

      ksec1(01)   =    001
      ksec1(22)   =    098     ! sub_centre should be set to 98 when archiving at ECMWF.
      ksec1(24)   =    001     ! local extension to be used.  see GRIBEX ksec2 definition on the web	
      ksec1(37)   =    001     ! I use the ECMWF standard for operational analyses/forecasts. 
                               ! Should be re-considered

      if     (mars_class.eq.'dk')then
         marcla=103
         ksec1(02)   =    094     ! Copenhagen(DMI) in WMO code table 0
      else if(mars_class.eq.'es')then
         marcla=116
         ksec1(02)   =    082     ! Norrkoping(SMHI) in WMO code table 0
      else if(mars_class.eq.'fi')then
         marcla=104
         ksec1(02)   =    086     ! Helsinki(FMII) in WMO code table 0
      else if(mars_class.eq.'ie')then
         marcla=110
         ksec1(02)   =    082     ! Norrkoping(SMHI) in WMO code table 0
      else if(mars_class.eq.'is')then
         marcla=109
         ksec1(02)   =    082     ! Norrkoping(SMHI) in WMO code table 0
      else if(mars_class.eq.'nl')then
         marcla=112
         ksec1(02)   =    099     ! DeBilt(KNMI) in WMO code table 0
      else if(mars_class.eq.'no')then
         marcla=113
         ksec1(02)   =    088     ! Oslo(met.no) in WMO code table 0
      else if(mars_class.eq.'se')then
         ksec1(02)   =    082     ! Norrkoping(SMHI) in WMO code table 0
         marcla=117
      else
         write(6,'(3a)')'mars_class',mars_class,' not expected. Stop and think!' 
         call abort 
      endif
      ksec1(38)   =    marcla

      if(mars_type.eq.'3v')then
         martyp=005  
      else if(mars_type.eq.'4v')then
         martyp=006  
      else if(mars_type.eq.'fc')then
         martyp=009
      else
         write(6,'(3a)')'mars_type ',mars_type,' not expected. Stop and think!'  
         call abort
      endif
      ksec1(39)   =   martyp

!     ksec1(40)   =   stream.  Daily analysis = 1025   ECMWF convention
      if(mars_stream.eq.'da')then
         marstr=1025
      else
         write(6,'(3a)')'mars_type ',mars_stream,' not expected. Stop and think!'  
         call abort
      endif
      ksec1(40)   =   marstr
      ksec1(41)   =   transfer(mars_exp,ksec1(41))
      ksec1(42)   =    000      !   not used
      ksec1(43)   =    000      !   not used


!     use either 16 or 24 bits for every field - 
!     HIRLAM packs in varying number of bits depending on the accuracy wanted, 
!     I change here to two or three bytes since
!     GRIBEX doesn't like zero bits which is used for some HIRLAM constant fields
      if(ksec4(2).gt.16)then
         ksec4(2)=24
      else
         ksec4(2)=16
      endif

!     checkprint of the output GRIB header sections
      if(print)then
         write(6,'(a,i4)')'output ksec1 for record',nrec
         write(6,'(10i8)')(ksec1(j),j=1,43)
         write(6,'(a,i4)')'output ksec2 for record',nrec
         write(6,'(10i8)')(ksec2(j),j=1,22)
         write(6,'(a,i4)')'output rsec2 for record',nrec
         write(6,'(12f10.2)')(rsec2(j),j=1,10)
         if(ksec1(7).eq.109)write(6,'( 2g12.4)')(rsec2(10+j),j=1,nmlev*2)  
         write(6,'(a,i4)')'output ksec4 for record',nrec
         write(6,'(12i8)')(ksec4(j),j=1,11)
      endif


      lenp=npts
      iret=0
      leng=jpgrib
      call gribex(ksec0,ksec1,ksec2,rsec2,ksec3,rsec3,ksec4,field,lenp,grib,leng,word,'C',iret)
      if(print)write(6,'(a,3i8)')'gribex coding done. record,word,iret=',nrec,word,iret
      if(iret.gt.0)then
         write(6,'(a,i6,a,i3)')'gribex C failed in record=',nrec,' error code=',iret
         write(6,'(a)')'call abort'
         call abort
      endif

!     write to the pressure level file
      if(ksec1( 7).eq.100)then
         call pbwrite(luplev,grib,word*4,iret)
         num_plev=num_plev+1
         ind3=index(filplev,'  ')
         if(print)write(6,'(a,i3.3,3i4.3,i6,2a)')'pbwrite wrote plev record #', num_mlev, &
                  ksec1(6),ksec1(7),ksec1(8),word,' words to ',filplev(1:ind3-1)

         if(plev_1.lt.-999)plev_1=ksec1( 8)  ! plev_1 remembers the first existing pressure level to set par
         if(ksec1( 8).eq.plev_1)then
            write(ppartab(kpind:kpind+7),'(i3.3,a1,i3.3,a1)')ksec1(6),'.',ksec1(1),'/'
            kpind=kpind+8
         endif
         if(ppar_1.lt.-999)ppar_1=ksec1( 6)  ! ppar_1 remembers the first existing parameter
                                             ! purpose: to define plevtab
         if(ksec1( 6).eq.ppar_1)then
            write(plevtab(klind:klind+4),'(i4.4,a1)')ksec1( 8),'/'
            klind=klind+5
         endif
         pressure_levels=.true.

!     write to one of all the surface level files
      else if(ksec1( 7).eq.105)then
         do k=1,nklev
            if(ksec1(8).eq.klev(k))then
               call pbwrite(lusurf(k),grib,word*4,iret)
               num_surf(k)=num_surf(k)+1
               num_105    =num_105    +1
               ind3=index(filsurf(k),'  ')
               if(print)write(6,'(a,i3.3,3i4.3,i6,2a)')'pbwrite wrote surface record #',num_surf(k), &
                        ksec1(6),ksec1(7),ksec1(8),word,' words to ',filsurf(k)(1:ind3-1)

               write(partab(k)(kind(k):kind(k)+7),'(i3.3,a1,i3.3,a1)')ksec1(6),'.',ksec1(1),'/'
               kind(k)=kind(k)+8
            endif
         enddo
         surface_levels=.true.

!     write to model level file
      else if(ksec1( 7).eq.109)then
         call pbwrite(lumlev,grib,word*4,iret)
         num_mlev=num_mlev+1
         ind3=index(filmlev,'  ')
         if(print)write(6,'(a,i3.3,3i4.3,i6,2a)')'pbwrite wrote mlev record #', num_mlev, &
                        ksec1(6),ksec1(7),ksec1(8),word,' words to ',filmlev(1:ind3-1)
         if(ksec1( 8).eq.01)then
            write(mpartab(kmind:kmind+7),'(i3.3,a1,i3.3,a1)')ksec1(6),'.',ksec1(1),'/'
            kmind=kmind+8
         endif
         model_levels=.true.
      endif

      go to 1

    2 continue

!     that's all. close all the files.
      write(6,'(i4,a,i4,a)')record-1,' records read  ',num_plev+num_105+num_mlev,' records coded. Finished.'
      call pbclose(luin,iret)
      if(print)then
         ind1=index(filin,'  ')
         write(6,'(2a)')filin(1:ind1-1),' pbclosed. '
      endif

      call pbclose(luplev,iret)
      if(print)then
         ind1=index(filplev,'  ')
         write(6,'(2a,i4)')filplev(1:ind1-1),' pbclosed. num_plev=',num_plev
      endif

      do k=1,nklev
         call pbclose(lusurf(k),iret)
         if(print)then
            ind1=index(filsurf(k),'  ')
            write(6,'(2a,i4)')filsurf(k)(1:ind1-1),' pbclosed. num_surf=',num_surf(k)
         endif
      enddo

      call pbclose(lumlev,iret)
      if(print)then
         ind1=index(filmlev,'  ')
         write(6,'(2a,i4)')filmlev(1:ind1-1),' pbclosed. num_mlev=',num_mlev
      endif


      if(create_archive_script)then
!     here follows the creation of the MARS Archive script 'archiving_script.ksh'
!     ---------------------------------------------------------------------------

!     N.B.!  It is necessary to list the parameters in param exactly in the order 
!     they were written to the source file. 
!     Hence it is practical to create the archiving script in here where the order is found out.
!     the syntax for param is par.tab (parameter code . table 2 version which is 001 for HIRLAM)
!     each par.tab separated by /

!     write the start of the archiving script to fort.89
      write(89,'(a)')'#!/bin/ksh'
      write(89,'(a)')'set -vx'
      write(89,'(a,i4.4)')
      write(89,'(a)')'cat >  marsarch <<@@'

!     then write the MARS 'archive' instructions
      if(pressure_levels)then          
         write(89,'( a)')               'archive,'
         ind1=index(mars_database,'  ')
         write(89,'(3a)')               '    database   =',mars_database(1:ind1-1),','
         write(89,'(3a)')               '    class      =',mars_class,','
         write(89,'(3a)')               '    type       =',mars_type,','
         write(89,'(3a)')               '    stream     =',mars_stream,','
         write(89,'(3a)')               '    expver     =',mars_exp,','
         write(89,'(a,f3.1,a,f3.1,a)')  '    resol      =',float(ksec2(09))*0.001,'/', &
                                                           float(ksec2(10))*0.001,','
         if(ksec1(10).eq.00)then
            write(89,'(a,i4.4,2i2.2,a)')'    date       =', ksec1(21)   *100+ksec1(10), &
                                                            ksec1(11),ksec1(12),','
         else
            write(89,'(a,i4.4,2i2.2,a)')'    date       =',(ksec1(21)-1)*100+ksec1(10), &
                                                            ksec1(11),ksec1(12),','
         endif
         
         write(89,'(a,i2.2,a)')         '    time       =',ksec1(13),'00,'
         write(89,'(a,i2.2,a)')         '    step       =',ksec1(16),','
         write(89,'(a)')                '    levtype    =pl,'
         ind1=index(plevtab,'##')
         write(89,'(3a)')               '    level      =',plevtab(1:ind1-2),','
         ind1=index(ppartab,'##')
         write(89,'(3a)')               '    param      =',ppartab(1:ind1-2),','
         ind1=index(filplev,'  ')
         write(89,'(3a)')               '    source     ="',filplev(1:ind1-1),'"'
      endif

      if(model_levels)then 
         write(89,'( a)')               'archive,'
         ind1=index(mars_database,'  ')
         write(89,'(3a)')               '    database   =',mars_database(1:ind1-1),','
         write(89,'(3a)')               '    class      =',mars_class,','
         write(89,'(3a)')               '    type       =',mars_type,','
         write(89,'(3a)')               '    stream     =',mars_stream,','
         write(89,'(3a)')               '    expver     =',mars_exp,','
         write(89,'(a,f3.1,a,f3.1,a)')  '    resol      =',float(ksec2(09))*0.001,'/', &
                                                           float(ksec2(10))*0.001,','
         if(ksec1(10).eq.00)then
            write(89,'(a,i4.4,2i2.2,a)')'    date       =', ksec1(21)   *100+ksec1(10), &
                                                            ksec1(11),ksec1(12),','
         else
            write(89,'(a,i4.4,2i2.2,a)')'    date       =',(ksec1(21)-1)*100+ksec1(10), &
                                                            ksec1(11),ksec1(12),','
         endif
         
         write(89,'(a,i2.2,a)')         '    time       =',ksec1(13),'00,'
         write(89,'(a,i2.2,a)')         '    step       =',ksec1(16),','
         write(89,'(a)')                '    levtype    =ml,'
         write(89,'(a,i2.2,a)')         '    level      =01/to/',nmlev,','
         ind1=index(mpartab,'##')
         write(89,'(3a)')               '    param      =',mpartab(1:ind1-2),','
         ind1=index(filmlev,'  ')
         write(89,'(3a)')               '    source     ="',filmlev(1:ind1-1),'"'
      endif

      if(surface_levels)then
      do k=1,nklev
         if(num_surf(k).gt.0)then       !    all files don't contain all surface levels in klev 
         write(89,'( a)')               'archive,'
         ind1=index(mars_database,'  ')
         write(89,'(3a)')               '    database   =',mars_database(1:ind1-1),','
         write(89,'(3a)')               '    class      =',mars_class,','
         write(89,'(3a)')               '    type       =',mars_type,','
         write(89,'(3a)')               '    stream     =',mars_stream,','
         write(89,'(3a)')               '    expver     =',mars_exp,','
         write(89,'(a,f3.1,a,f3.1,a)')  '    resol      =',float(ksec2(09))*0.001,'/', &
                                                           float(ksec2(10))*0.001,','
         if(ksec1(10).eq.00)then
            write(89,'(a,i4.4,2i2.2,a)')'    date       =', ksec1(21)   *100+ksec1(10), &
                                                            ksec1(11),ksec1(12),','
         else
            write(89,'(a,i4.4,2i2.2,a)')'    date       =',(ksec1(21)-1)*100+ksec1(10), &
                                                            ksec1(11),ksec1(12),','
         endif
         
         write(89,'(a,i2.2,a)')         '    time       =',ksec1(13),'00,'
         write(89,'(a,i2.2,a)')         '    step       =',ksec1(16),','
         write(89,'(a)')                '    levtype    =sfc,'
         write(89,'(a,i3.3,a)')         '    level      =',klev(k),','
         ind1=index(partab(k),'##')
         write(89,'(3a)')               '    param      =',partab(k)(1:ind1-2),','
         ind1=index(filsurf(k),'  ')
         write(89,'(3a)')               '    source     ="',filsurf(k)(1:ind1-1),'"'
         endif              !    if num_surf.gt.0
      enddo
      endif

!     write the rest of the archive script to fort.89
      write(89,'(a)')'@@'
      write(89,'(a)')'mars < marsarch'
      write(89,'(a)')'rm -f marsarch'
!      write(89,'(3a)')'rm -fr ',ut_dir,'  || true'
      write(89,'(a)')'exit'

      write(6,'(a)')'an archiving_script.ksh has been created.'

      endif          !   create_archiving_script

      stop
      end

!     just to get the max & min for check print
      subroutine mamemi(f,nxny,fmax,fmean,fmin)
      implicit none
      integer i,nxny
      real f(*),fmax,fmean,fmin
      fmin = 1.e12
      fmax =-1.e12
      fmean=0.
      do  i=1,nxny
      fmin =min(f(i),fmin)
      fmax =max(f(i),fmax)
      fmean=fmean+f(i)
      enddo
      fmean=fmean/float(nxny)
      return
      end
 
