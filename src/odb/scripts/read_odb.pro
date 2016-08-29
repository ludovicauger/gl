PRO Read_ODB,file,out,nmax=nmax,nchan=nchan,nde=nde,$
     limits=limits,rres=rres,swap=swap,help=help,convert_rads=convert_rads


if keyword_set(help) or n_params() eq 0 then begin
print,'READ_ODB_EXTRACT_U - unformatted read'
print,'Reads unformatted file output from OBD extraction fortran'
print,'Requires SQL information to be present at head of file e.g.:'
print,'  CREATE VIEW myview AS'                                            
print,'  SELECT lat, lon, body.len, fg_depar, status@body '                
print,'  FROM hdr, body, sat, atovs, update_1'                             
print,'  WHERE obstype=7 AND satid=784'                                    
print,'  END-SQL'
print,'FILE	ENTRY	Ascii filename'
print,'OUT	EXIT	Results structure'
print,'KEYWORDS:
print,'NMAX	KEYW	max number records to read (DEF=100000)'
print,'NCHAN	KEYW	number channels expected (DEF=324)'
print,'NDE	KEYW    set to return the number of variables in the output'
print,'LIMITS	KEYW	4 element area limit: [Latmin, Lonmin, Latmax, Lonmax]'
print,'        		defaults [-90,-180,90,180] '
print,'RRES	KEYW	o set reading resolution (def=1; read all records)'
print,'SWAP	KEYW	To swap endian on opening. E.g. if file written on Linux, read on rs6000'
print,'HELP	KEYW'
return
endif

if not keyword_set(nchan) then nchan=324
if not keyword_set(rres) then rres=1
if not keyword_set(limits) then limits=[-90.,-180,90,180]
if not keyword_set(convert_rads) then convert_rads=0
iu=2
close,iu
h='----------------------------------------------'
rad2deg=180./3.14159

 spawn,'echo `arch`',res   ; find machine architecture
 ARCH=res(0)
 if not(keyword_set(swap)) then swap=1
 openr,iu,file,f77_unf=1,rawio=1,swap_endian=swap
 if keyword_set(swap) then print,'Opening file with SWAP_ENDIAN'
       
; read and cheeck SQL header info **********************************************
 readu,iu,h
 res=strsplit(h,/extract)
 if res(0) ne 'CREATE' then begin
   str='FILE does not have "CREATE VIEW" on 1st line: SQL missing?'
   print,str
  close,iu
   return
 endif
 hall=''
 first=''
 for i=0,100 do begin
  readu,iu,h & r=strsplit(h,/extract) & first=strtrim(r(0))
  if first eq 'FROM' then goto,endhead 
  hall=hall+' '+h
 endfor
endhead:
 res=strsplit(hall,/extract)

 nd=n_elements(res)
 zlat=where(res eq 'lat,')
 if zlat(0) eq (-1) then begin
  str='SQL did not request "lat", exiting'
  close,iu
  return
 endif
 zlon=where(res eq 'lon,')
 if zlon(0) eq (-1) then begin
  str='SQL did not request "lon", exiting'
  close,iu
  return
 endif
 zlen=where(res eq 'body.len,')
 if zlen(0) eq (-1) then begin
  str='SQL did not request "body.len", exiting'
  close,iu
  return
 endif
 z=indgen(nd)
 p=where(z ne 0 and z ne zlat(0) and z ne zlon(0) and z ne zlen(0),ct)
 content=res(z(p))   ; file contents (excluding lat, lon, body.len)
 index=z(p)-4        ; indicies of file contents
 print,'FILE contains:'
 for i=0,ct-1 do print,i,'  ',content(i)
 nde=n_elements(content)
 for i=0,nde-1 do content(i)=strsplit(content(i),',',/extract) ;(remove , from strings)
 close,iu	   
; Read data section of file ******************************************
 
if not keyword_set(nmax) then nmax=100000    ; Max no. soundings read
;loc=fltarr(2,nmax)             ; full lat/lon array
header1=fltarr(2)              ; header array (lat/lon)
header2=long(0)                ; header 'array' (nchan)
temp=fltarr(nchan,nde)         ; temp array for reading soundings

data_tmp=fltarr(nchan,nde,nmax)
loc_tmp=fltarr(2,nmax)

h='----------------------------------------------'
nheader=0
   openr,iu,file,f77_unf=1,rawio=1,swap_endian=swap
   while strtrim(h) ne 'END-SQL' and nheader lt 48 do begin
    nheader=nheader+1
    readu,iu,h
   endwhile 
;   print,nheader,' Header records'
   close,iu

   openr,iu,file,f77_unf=1,swap_endian=swap
   h=''
 for i=0,nheader-1 do readu,iu,h ;read off header records
on_ioerror,EOF
  
nobs=long(-1) & mobs=long(-1)
while nobs lt nmax-1 do begin 
 readu,iu,header1,header2
 loc1=[header1(1),header1(0)]
 if (convert_rads ne 0) then loc1=loc1/rad2deg
 nc=fix(header2)
    if (nc ne nchan and nc ne 0) then begin
      print,'Data segment has =/= ',nchan,' channels; not loading: ',nc,' Ob:',nobs
       temp1=fltarr(nc,nde)
       readu,iu,temp1
    endif else begin            
       readu,iu,temp
        if not (loc1(0) lt limits(1) or loc1(0) gt limits(3) or $
            loc1(1) lt limits(0) or loc1(1) gt limits(2)) then begin
          mobs=mobs+1                        ; count obs read
	   if mobs mod rres eq 0 then begin
	    nobs=nobs+1                      ; count obs loaded
            data_tmp(*,*,nobs)=temp
            loc_tmp(*,nobs)=loc1
	   endif
        endif ; area check
    endelse
endwhile
EOF:
close,iu

nobs=nobs-1

out=0
out={nchan:nchan,nde:nde,nobs:long(nobs),content:content,d:data_tmp(*,*,0:nobs-1),$
     loc:loc_tmp(*,0:nobs-1)}

close,iu

return

end
