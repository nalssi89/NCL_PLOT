ECMWDABA=getenv("ECMWDABA")
ECMWGIFD=getenv("ECMWGIFD")
load "$NCARG_ROOT/lib/ncarg/nclscripts/csm/gsn_code.ncl"
load "$NCARG_ROOT/lib/ncarg/nclscripts/csm/gsn_csm.ncl"
load "$NCARG_ROOT/lib/ncarg/nclscripts/csm/contributed.ncl"
load "$ECMWDABA/kma_contributed.ncl"
external ARPSCAPE "$ECMWDABA/ecmw_post_draw_cptp.so"

begin

errMsg = NhlGetErrorObjectId()
setvalues errMsg
"errLevel" : "Fatal" ; only print Fatal messages
end setvalues

;; Set Time Environment
  ANLTIM=getenv("ANLTIM")
  timestep=getenv("fff")

  itime=stringtointeger(timestep) - 3
  timestep2=sprinti("%0.3i",itime)


  SYY=str_get_cols(ANLTIM,0,3)
  SMM=str_get_cols(ANLTIM,4,5)
  SDD=str_get_cols(ANLTIM,6,7)
  SHH=str_get_cols(ANLTIM,8,9)

; dir = "/g1/GRIB/MODL/ECMW/T127/"+SYY+SMM+"/"+SDD+SHH+"/"
; dir = "/op/nwp/post/EXTJ/ECMW/OPER/DAIN/"+SYY+SMM+"/"+SDD+SHH+"/"
  dir = "/ndss/ARCV/NWP/GRIB/MODL/ECMW/T127/"+SYY+SMM+"/"+SDD+SHH+"/"
   pr = "e025_v025_nhem_h"+timestep+"."+ANLTIM+"00.gb1"
    a = addfile(dir+pr+".grb1", "r")
  rain1= a->TP_GDS0_SFC({0:65},{70:180})

; names = getfilevarnames(a)
; print(names)

; output_path = ECMWGIFD+"/"
; output_path = "/dss2/data/ehcho/MODL/ECMW/GIFD/"+ANLTIM+"/"
; output_path = "/ndss/dss2/data/ehcho/MODL/ECMW/GIFD/"+ANLTIM+"/"
  output_path = "/h3/home/kma/ehcho/WEBD/MODL/ECMW/GIFD/"+ANLTIM+"/"
  output = output_path +"ecmw_asia_lgtidx_ft03_pa4_s"+timestep+"_"+ANLTIM

  system("mkdir -p "+output_path)

  tk  =  a->T_GDS0_ISBL(::-1,{0:65},{70:180})
  rh  =  a->R_GDS0_ISBL(::-1,{0:65},{70:180})
  hgt = a->GH_GDS0_ISBL(::-1,{0:65},{70:180})

  p   = a->lv_ISBL2(::-1)
  pres  = new ( dimsizes(tk), float)

  dim = dimsizes(tk)
  nz  = dim(0)
  ny  = dim(1)
  nx  = dim(2)

  do k=0,nz-1
  pres(k,:,:) = p(k)
  end do
 
  lat  = a->g0_lat_0({0:65})
  lon  = a->g0_lon_1({70:180})

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
  rain = new ( dimsizes(rain1), float)

  if ( timestep .eq. "000" ) then
  rain = 0.0
  else 
   pr2= "e025_v025_nhem_h"+timestep2+"."+ANLTIM+"00.gb1"
    b = addfile(dir+pr2+".grb1", "r")
  rain2= b->TP_GDS0_SFC({0:65},{70:180})
  rain = (rain1-rain2)*1000.0
  end if

;;========================================================
;; Calculate Mixing Ratio (kg/kg) using by "mixhum_ptrh"
;;========================================================
  wmr = mixhum_ptrh( pres, tk, rh, 1 )

;;========================================================
;; Calculate CAPE 
;;========================================================

  cptp  = new ( dimsizes(rain), float)
  cape  = new ( dimsizes(rain), float)
  cptp1 = new ( dimsizes(rain), float)
  cape1 = new ( dimsizes(rain), float)

  pclmethod = 3   ; 1(SBCAPE), 2(MLCAPE), 3(MUCAPE)
; ARPSCAPE::ARPS_BE1(nx,ny,nz,pres,hgt,tk,wmr,pclmethod,lcl,lfc,el,li,cape,mcape,cin,tcap,cptp,pclpres,pclhgt)
  ARPSCAPE::ARPS_BE1(nx,ny,nz,pres,hgt,tk,wmr,pclmethod,cptp,cape)

  pclmethod = 1   ; 1(SBCAPE), 2(MLCAPE), 3(MUCAPE)
  ARPSCAPE::ARPS_BE1(nx,ny,nz,pres,hgt,tk,wmr,pclmethod,cptp1,cape1)

  lon@units  = "degrees_east"
  lat@units  = "degrees_north"
  cptp!0    = "lat"
  cptp!1    = "lon"
  cptp&lon  = lon
  cptp&lat  = lat

  copy_VarCoords(cptp,cape)

  if ( timestep .ne. "000" ) then
  cptp = where( rain .ge. 0.5, cptp, 0.0 )
  end if
  
  cptp = smth9(cptp,0.5,0.25,False)
  cape = smth9(cape1,0.5,0.25,False)
  
; printVarSummary(cape)
; print(cape(100,100))
; print(cin(:,100,100))

;;========================================================
;; PLOT
;;========================================================
  type ="png"
  type@wkWidth  = 800
  type@wkHeight = 800
  wks = gsn_open_wks(type,output)
  gsn_define_colormap(wks, "WhBlGrYeRe") 

  res = True
  res@vpWidthF  = 0.900  ; Width
  res@vpHeightF = 1.00   ; Height
  res@vpXF      = 0.003  ; Start X ;; Don't Touch
  res@vpYF      = 1.00   ; Start Y ;; Don't Touch

  res@gsnDraw  = False
  res@gsnFrame = False
;
  res@mpOutlineBoundarySets         = "National"
  res@mpNationalLineColor           = "gray35"            ; black color
  res@mpGeophysicalLineThicknessF   = 2.5
  res@mpGeophysicalLineColor        = "gray25"

  res@mpPerimOn                 = True
  res@mpPerimLineThicknessF     = 3.0
  res@mpPerimDrawOrder          = "PreDraw"
  res@mpGridAndLimbOn           = True
  res@mpOutlineOn               = True
  res@mpGridLineDashPattern     = 2
  res@mpGridLineDashSegLenF     = 0.10           ;; dash line density
  res@mpGridSpacingF            = 10.0
  res@mpDataBaseVersion         = "MediumRes"
  res@mpDataSetName             = "Earth..4"
  res@mpFillOn                  = True
  res@mpLandFillColor           = "lightyellow"  ;; Land Area Color
  res@mpOceanFillColor          = "lightcyan"    ;; Ocean Area Color

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
; Plot GDPS LC40km's Area (Projection)
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
  res@mpLimitMode         = "Corners"
  res@mpLeftCornerLatF    = 28.60127 ; 9.58
  res@mpRightCornerLatF   = 45.77699 ; 53.5
  res@mpLeftCornerLonF    = 114.3381 ; 99.6
  res@mpRightCornerLonF   = 141.2915 ; 176.5

  res@mpProjection ="LambertConformal"
  res@mpLambertParallel1F = 30.0      ; two parallels
  res@mpLambertParallel2F = 60.0
  res@mpLambertMeridianF  = 126.0

  res@tfDoNDCOverlay      = False
  res@gsnAddCyclic        = False

;================================================================
  plot = gsn_csm_map(wks,res) ;;;; MAP

;; Draw latitude and longitude text label inside plot area

  lat_txt        = ispan(10,50,10)
  lon_txt        = ispan(50,190,10)

  res@tmYRValues = lat_txt
  res@tmYLValues = lat_txt
  res@tmXTValues = lon_txt
  res@tmXBValues = lon_txt

  nyv = dimsizes(res@tmYRValues)
  nxv = dimsizes(res@tmXTValues)

  res@amOn = False

  x              = new(nxv,float)
  y              = new(nyv, float)
  xlabels        = new(nxv,string)
  ylabels        = new(nyv, string)
  latlong_txt1   = new(nxv,graphic)
  latlong_txt2   = new(nyv,graphic)

  plot = add_map_latlongTXT(wks,plot,res)   ;; function in kma_contributed.ncl


;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
;
; plot CPTP
;
  res1 = res
  res1@gsnDraw  = False
  res1@gsnFrame = False
  res1@cnLinesOn = False
  res1@cnLineLabelsOn = False
  res1@cnInfoLabelOn = False
  res1@gsnSpreadColors = True
  res1@cnFillOn = True
  res1@cnFillMode          = "RasterFill"
  res1@cnRasterSmoothingOn = True

  res1@cnLevelSelectionMode = "ExplicitLevels"
  res1@cnLevels =(/ 1.0, 5.0, 10.0, 20.0, 30.0, 40.0, 50.0, 100.0, 200.0, 300.0 /)
  res1@cnFillColors =(/-1,10,20,30,40,50,60,70,80,90,100/)

  res1@lbLabelBarOn = True
  res1@cnConstFLabelOn = False
; res1@pmLabelBarDisplayMode = "Always"
  res1@lbOrientation = "Vertical"
  res1@pmLabelBarSide = "Right"
  res1@pmLabelBarWidthF = 0.04
  res1@pmLabelBarOrthogonalPosF = 0.01
; res1@cnLabelBarEndStyle = "ExcludeOuterBoxes"
  res1@lbLabelFontHeightF = 0.010

  cptp_plot = gsn_csm_contour(wks,cptp,res1)

  delete(res1)
  delete(cptp)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
; res2
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

  res2 = res
  res2@gsnDraw  = False
  res2@gsnFrame = False
  res2@cnInfoLabelOn = False
  res2@cnLineLabelPlacementMode = "Constant"
  res2@cnInfoLabelOrthogonalPosF = 0.07
  res2@cnLineLabelsOn      = False
  res2@cnFillOn = True
  res2@cnLevelSelectionMode = "ExplicitLevels"
  res2@cnLevels =(/500.,1500.,3000./)
  res2@cnLineColor  = "blue4"
  res2@cnLineThicknesses = 3.0
  res2@cnFillColors = (/"Transparent","blue1","blue2","blue4"/)
; res2@cnFillDotSizeF       = 0.0015
  res2@lbLabelBarOn = False

  res2@cnMonoFillPattern    = False              ; want multiple patterns
  res2@cnFillPatterns       = (/17,17,17,17/) ; the patterns
  res2@cnMonoFillScale      = False              ; want different densities
  res2@cnFillScales         = (/1.0,0.8,0.6,0.4/)  ; the densities
  res2@gsnLeftString   = ""
  res2@gsnRightString  = ""

  cape_plot = gsn_csm_contour(wks,cape,res2)

  delete(cape)
  delete(res2)
   
;
; Plot text information
;
  getvalues plot
    "vpWidthF"  : vpw
    "vpHeightF" : vph
    "vpXF"      : vpx
    "vpYF"      : vpy
  end getvalues

  ib   = 1.0-vph-(1.0-vpy)-0.003  ;; bottom y-point
  itop = vpy                      ;; top    y-point
  ir   = vpw                      ;; right  x-point
  il   = vpx

  run_date=ANLTIM

  utc_date = DateText(run_date,"UTC")
  kst_date = DateText(GMT2KST(run_date),"KST")

  a_hour ="+" + timestep

;;;  Title
  amres = True
  amres@txFontHeightF = 0.014
  amres@txFont = 26
  amres@txFontColor = "Black"
  amres@txJust ="BottomLeft"
; gsn_text_ndc(wks,"CPTP(Cloud Physics Thunder Parameter) : Lightning(CPTP~F34~3~F26~1) ",il,itop,amres)
  gsn_text_ndc(wks,"Lightning Index(CPTP~F34~3~F26~1), CAPE(~F34~3~F26~500) ",il,itop,amres)
  amres@txJust ="BottomRight"
  gsn_text_ndc(wks,"ECMWF(T1279 L137)",ir,itop,amres)

;;;  Time Label
  valid_date = DateCalcPlus(run_date,stringtointeger(timestep))         ;; new func
  valid_utc  = DateText(valid_date,"UTC")
  init_utc   = DateText(run_date,"UTC")
  valid_kst  = DateText(GMT2KST(valid_date),"KST")
  init_kst   = DateText(GMT2KST(run_date),"KST")

  amres@txFont = 21
  amres@txFontHeightF = 0.012
;; UTC
  amres@txFontColor = "Red"
  amres@txJust ="TopRight"
  gsn_text_ndc(wks,"VALID: "+valid_utc+"("+a_hour+"h)",il+0.27,ib,amres)
  gsn_text_ndc(wks,"TIME: "+init_utc,ir,ib,amres)
;; KST
  amres@txFontColor = "Black"
  gsn_text_ndc(wks,valid_kst+"("+a_hour+"h)",il+0.27,ib-0.020,amres)
  gsn_text_ndc(wks,init_kst,ir,ib-0.020,amres)

  delete(amres)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
;; Draw border line of Korea Peninsula using LDPSDABA/high_korea_map.dat
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
      res_poly = True
      map_path = "./"
      fname =  map_path+"high_korea_map2.dat"
      nrow = numAsciiRow(fname)
      mpdata = asciiread(fname, (/nrow, 2/), "float")
      nm = 0
      ng = new(21495, graphic)
      do while ( nm .lt. nrow )

         np = floattointeger( mpdata(nm,0) )
         undef("xx")
         undef("yy")
         xx = new(np,"float")
         yy = new(np,"float")

         nstart = nm+1

         xx(0) = mpdata(nstart,0)
         yy(0) = mpdata(nstart,1)

         do i= nstart+1, np+nm
           xx(i-nstart) = mpdata(i,0)
           yy(i-nstart) = mpdata(i,1)
         end do

         ng(nm) =gsn_add_polyline(wks,plot,xx,yy,res_poly)

         nm = nm+np+1

        delete(xx)
        delete(yy)
      end do

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
  overlay(plot,cptp_plot)
  overlay(plot,cape_plot)

  draw(plot)   ; This will draw attached polylines and map
  frame(wks)   ; Advanced frame.

  print("finish plot.... ")

  system("convert -trim -density 67 +repage "+output+".png "+output+".gif")
  system("rm -f "+output+".png")


end
