
IF ptype[t] EQ 'eps' THEN BEGIN
  ;set-up for postscript plot
  DEVICE,/CLOSE
  
  if get_png eq 'T' then begin
    ; Convert the image to a nice PNG by using the ImageMagik's convert routine
    pos_str=STRPOS(image_name,'eps')
    SPAWN, 'convert +antialias -density 300 ' + image_name + ' -resize 25% -flatten ' + STRMID(image_name,0,pos_str) + 'png'
    
    if n_elements(geom) ne 0 then begin
      ;Add the GRAS SAF logo to the PNG
      SPAWN, 'composite -geometry '+geom+' '+ RO_info.code_dir+'grassaflogo.png'+' '+STRMID(image_name,0,pos_str) + 'png'+' '+ $
            'tmp.png', EXIT_STATUS=exit_st
      if exit_st eq 0 then begin     
        SPAWN, 'mv tmp.png '+STRMID(image_name,0,pos_str) + 'png'
        SPAWN, 'rm tmp.png'
      endif
    endif
  endif
  
ENDIF ELSE BEGIN
  ;; catch all output
  snapshot = TVRD()
  TVLCT, r, g, b, /Get
  DEVICE, Z_Buffer=1
  SET_PLOT, thisDevice
  
  ;; put into image
  image24 = BytArr(3, res(0), res(1))
  image24(0,*,*) = r(snapshot)
  image24(1,*,*) = g(snapshot)
  image24(2,*,*) = b(snapshot)
  
  ;; write the file
  Write_PNG, image_name, image24
     
ENDELSE