
IF ptype[t] EQ 'eps' THEN BEGIN
  
  ; Define the PNG scale factor which scales the dimensions appropriately for the PS device
  png_scale_factor = 0.033875

  ;set-up for postscript plot
  SET_PLOT,'PS'

  DEVICE,/color,$
  filename=image_name,/Close_file,Xsize=res[0] * png_scale_factor, $
  Ysize=res[1] * png_scale_factor,xoffset=0,yoffset=0,SET_FONT='Helvetica', /TT_FONT
  
  ch=!P.charsize                                       ;plot character sizes
  chx=!P.charsize                                    

  if n_elements(get_png) eq 0 then get_png='F'
  
ENDIF ELSE BEGIN
  ;; save current device (e.g. X)
  thisDevice = !D.Name
  ;;Set to Z
  SET_PLOT, 'Z', /COPY
    
  ;; set resolution and erase any remains in Z buffer
  DEVICE, Set_Resolution=res, Z_Buffer=0
  ERASE

  ;;plot character sizes
  ch=1.0                            
  chx=1.1
                                  
ENDELSE
