 	subroutine read_elev(indice,relev,selev)
 	character*5 ch,indice(6074)
 	character*1 ip(6074,13),is(6074,13)
 	integer ifi(6074),ila(6074)
 	integer ielev_p(6074),ielev_s(6074)
 	integer elevp(4)
 	integer ielev
 	integer elevationde
        integer ios
 	integer relev(6074),selev(6074)
 	real zalti
 	open(3,file='Hongrie_meteo.lst',status='unknown',IOSTAT=ios)
        if(ios.ne.0) then
           write(*,*) ' PROBLEM IN OULAN_LAM_ELEV'
           write(*,*) ' when reading the file Hongrie_meteo.lst'
           write(*,*) ' YOU NEED to COPY THIS FILE IN YOUR WORKDIR '
         stop
        endif
 	do i=1,11
 	  read(3,*) 
 	end do
 	do i=1,6074
 	  read(3,'(a5,58x,i11,2x,i11,2x,13a1,2x,13a1)')indice(i),ifi(i),ila(i),(ip(i,j),j=1,13),(is(i,j),j=1,13)

 	if(ip(i,10).ne.' '.and.ip(i,11).ne.' '.and.
     &     ip(i,12).ne.' '.and.ip(i,13).ne.' ') then
  	  elevp(1)=ICHAR(ip(i,10))-48
	  elevp(2)=ICHAR(ip(i,11))-48
	  elevp(3)=ICHAR(ip(i,12))-48
	  elevp(4)=ICHAR(ip(i,13))-48
	  relev(i)=elevp(1)*1000+elevp(2)*100+elevp(3)*10+elevp(4)
 	elseif(ip(i,11).ne.' '.and.ip(i,12).ne.' '.and.
     &         ip(i,13).ne.' ') then
 	 elevp(1)=ICHAR(ip(i,11))-48
 	 elevp(2)=ICHAR(ip(i,12))-48
 	 elevp(3)=ICHAR(ip(i,13))-48 
 	 relev(i)=elevp(1)*100+elevp(2)*10+elevp(3)
 	elseif(ip(i,12).ne.' '.and.ip(i,13).ne.' ') then
  	 elevp(1)=ICHAR(ip(i,12))-48
  	 elevp(2)=ICHAR(ip(i,13))-48
 	 relev(i)=elevp(1)*10+elevp(2)
 	elseif(ip(i,13).ne.' ') then
  	 elevp(1)=ICHAR(ip(i,13))-48
 	 relev(i)=elevp(1)
 	else
  	 relev(i)=999999
 	endif 

 	if(is(i,10).ne.' '.and.is(i,11).ne.' '.and.
     &     is(i,12).ne.' '.and.is(i,13).ne.' ') then
 	 elevp(1)=ICHAR(is(i,10))-48
 	 elevp(2)=ICHAR(is(i,11))-48
 	 elevp(3)=ICHAR(is(i,12))-48
 	 elevp(4)=ICHAR(is(i,13))-48
 	 selev(i)=elevp(1)*1000+elevp(2)*100+elevp(3)*10+elevp(4)
 	elseif(is(i,11).ne.' '.and.is(i,12).ne.' '.and.
     &         is(i,13).ne.' ') then
 	 elevp(1)=ICHAR(is(i,11))-48
 	 elevp(2)=ICHAR(is(i,12))-48
 	 elevp(3)=ICHAR(is(i,13))-48
 	 selev(i)=elevp(1)*100+elevp(2)*10+elevp(3)
 	elseif(is(i,12).ne.' '.and.is(i,13).ne.' ') then
 	 elevp(1)=ICHAR(is(i,12))-48
 	 elevp(2)=ICHAR(is(i,13))-48
 	 selev(i)=elevp(1)*10+elevp(2)
 	elseif(is(i,13).ne.' ') then
 	 elevp(1)=ICHAR(is(i,13))-48
 	 selev(i)=elevp(1)
 	else
 	 selev(i)=999999
 	endif
 	end do
 	close(3)
        return
        end

        integer function elevation(ch,indice,relev,selev,zalti)
        character*5 ch,indice(6074)
        integer relev(6074),selev(6074)
        integer elevationde
        real zalti
 	!ch='69679'
 	ielev=elevationde(ch,indice,relev) 
 	if(ielev.eq.999999 ) then
 	  !ielev=elevationde(ch,indice,selev)
          ielev=INT(zalti)
  	  if(ielev.eq.999999) then
  	    !ielev=INT(zalti)
            ielev=elevationde(ch,indice,selev)
  	  endif
 	endif
 	elevation=ielev
 	return
 	end

 	integer function elevationde(ch,indice,elev)
 	character*5 ch,indice(6074)
 	integer i 
 	integer elev(6074)
 	do i=1,6074
           if(ch.eq. indice(i)) then
           !write(*,*) ch,indice(i),elev(i)
     	   elevationde=elev(i)
     	   goto 40 
        endif 
 	enddo
40 	continue
 	return
 	end 
