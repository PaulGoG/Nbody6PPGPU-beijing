      SUBROUTINE KICKGW(I1,I2,KOPT,IPATH,DMGW)
*
*
*       Recoil, mass and spin of the remnant of a compact merger.
*       ----------------------------------------------------------
*
*       Written July 2021 by Manuel Arca Sedda (kick.F as a basis).
*       Revised December 2026:
*       - the spins belong to the masses: spin 1 is the one of the
*         heavier body, q = m2/m1 <= 1, whatever the order of I1, I2;
*       - a spin of zero stays zero (it was reset to 0.5), a value
*         outside [0,1] is brought to the nearer bound;
*       - spin directions isotropic, the merger phase and the kick
*         direction (isotropic) from RAN2 alone, whose state is part
*         of the common dump: a restart repeats the draws;
*       - recoil of Campanelli et al. 2007 (ApJ 659, L5) with v_m of
*         Gonzalez et al. 2007 (PRL 98, 091101) and the hang-up term
*         of Lousto et al. 2012 (PRD 85, 084015);
*       - remnant spin for generic spins, Hofmann, Barausse &
*         Rezzolla 2016 (ApJ 825, L19; n_M = 3, n_J = 4);
*       - remnant mass of Jimenez-Forteza et al. 2017 (PRD 95,
*         064024) on the spin components along the orbital angular
*         momentum, returned as DMGW for the mass-loss correction of
*         the caller (two black holes only);
*       - the pair quantities of the record are formed from the two
*         bodies (the pair need not be a KS pair here).
*
*       The six draws, the remnant mass and the remnant spin do not
*       depend on KOPT; the kick speed does:
*       KOPT = -2  no kick;
*               -1  1.0D4 km/s (test);
*                0  fit in the mass ratio for spins near zero;
*                1  the fit above.
*
*       I1,I2   bodies (global coordinates and velocities current);
*       IPATH   1: called from MIX (CMBODY); 2: from COAL;
*       DMGW    radiated mass in N-body units (0 unless both bodies
*               are black holes).
*
      INCLUDE 'common6.h'
      integer bhspinfl,kicktype
      real*8 lambd1,alphac,xk2,xk3,acc1,acc2,xbeta,xxi,
     *      epsnov,eddfac,gamm1
      common/bse/lambd1,alphac,bhspinfl,kicktype,xk2,xk3,
     *      acc1,acc2,xbeta,xxi,epsnov,eddfac,gamm1
      REAL*8  RAN2,KGWMAS,KGWSPN
      REAL*8  VK(4)
      INTEGER I1,I2,KOPT,IPATH,IH,IL
      CHARACTER*15  WHICH
*       Recoil coefficients [km/s]; XI in degrees.
      REAL*8  CA,CB,CH,CXI,CV11,CVA,CVB,CVC
      PARAMETER (CA=1.2D4,CB=-0.93D0,CH=6.9D3,CXI=145.D0,
     &           CV11=3677.76D0,CVA=2481.21D0,CVB=1792.45D0,
     &           CVC=1506.52D0)
*
*
*       Heavier body first.
      IH = I1
      IL = I2
      IF (BODY(I2).GT.BODY(I1)) THEN
          IH = I2
          IL = I1
      END IF
      ZMH = BODY(IH)*ZMBAR
      ZML = BODY(IL)*ZMBAR
      QR = ZML/ZMH
      ETA = QR/(1.D0 + QR)**2
*
*       Spin magnitudes as they stand (zero is a spin).
      CHI1 = MIN(MAX(ASPN(IH),0.D0),1.D0)
      CHI2 = MIN(MAX(ASPN(IL),0.D0),1.D0)
      AS1 = MIN(MAX(ASPN(I1),0.D0),1.D0)
      AS2 = MIN(MAX(ASPN(I2),0.D0),1.D0)
*
*       Six draws in a fixed order, whatever KOPT.
      CTH1 = 2.D0*RAN2(IDUM1) - 1.D0
      CTH2 = 2.D0*RAN2(IDUM1) - 1.D0
      DPHI = TWOPI*RAN2(IDUM1)
      PHASE = TWOPI*RAN2(IDUM1)
      CZK = 2.D0*RAN2(IDUM1) - 1.D0
      AZK = TWOPI*RAN2(IDUM1)
      STH1 = SQRT(MAX(1.D0 - CTH1**2,0.D0))
      STH2 = SQRT(MAX(1.D0 - CTH2**2,0.D0))
*
*       Spin vectors (orbital angular momentum along z, spin 1 in
*       the x-z plane) and their combinations.
      S1X = CHI1*STH1
      S1Z = CHI1*CTH1
      S2X = CHI2*STH2*COS(DPHI)
      S2Y = CHI2*STH2*SIN(DPHI)
      S2Z = CHI2*CTH2
      DPAR = (S1Z - QR*S2Z)/(1.D0 + QR)
      DPER = SQRT((S1X - QR*S2X)**2 + (QR*S2Y)**2)/(1.D0 + QR)
      SPAR = 2.D0*(S1Z + QR**2*S2Z)/(1.D0 + QR)**2
*
*       Recoil components [km/s]: mass asymmetry, in-plane spin term
*       and the term along the orbital angular momentum.
      XIR = CXI*TWOPI/360.D0
      VM = CA*ETA**2*SQRT(MAX(1.D0 - 4.D0*ETA,0.D0))*(1.D0 + CB*ETA)
      VPERP = CH*ETA**2*DPAR
      VPAR = 16.D0*ETA**2*DPER*
     &       (CV11 + CVA*SPAR + CVB*SPAR**2 + CVC*SPAR**3)*COS(PHASE)
      VFIT = SQRT((VM + VPERP*COS(XIR))**2 + (VPERP*SIN(XIR))**2 +
     &            VPAR**2)
*
      IF (KOPT.EQ.1) THEN
          VKICK = VFIT
      ELSE IF (KOPT.EQ.0) THEN
*       Approximation of the kick against q for spins of 0.01.
          VKICK = 212.18D0*QR**1.2D0/(86.7878D0*QR**1.2D0 + 2.0D0)
          VKICK = VKICK*EXP(-0.769689D0*QR**4.2D0)
          VKICK = 10.D0**VKICK
      ELSE IF (KOPT.EQ.-1) THEN
          VKICK = 1.0D4
      ELSE
*       KOPT = -2 (READSE stops on a value outside -2 to 1).
          VKICK = 0.D0
      END IF
*
*       Remnant spin and mass.
      CT12 = STH1*STH2*COS(DPHI) + CTH1*CTH2
      CHIF = KGWSPN(QR,CHI1,CHI2,CTH1,CTH2,CT12)
      ZMF = ZMH + ZML
      DMGW = 0.D0
      IF (KSTAR(I1).EQ.14.AND.KSTAR(I2).EQ.14) THEN
          ZMF = KGWMAS(ZMH,ZML,S1Z,S2Z)
          DMGW = (ZMH + ZML - ZMF)/ZMBAR
          DMGW = MAX(DMGW,0.D0)
      END IF
*
*       Isotropic kick direction.
      SZK = SQRT(MAX(1.D0 - CZK**2,0.D0))
      VK(1) = COS(AZK)*SZK*VKICK
      VK(2) = SIN(AZK)*SZK*VKICK
      VK(3) = CZK*VKICK
      VK(4) = VKICK
*
*       Pair quantities from the two bodies.
      RIJ2 = 0.D0
      VIJ2 = 0.D0
      DO 5 K = 1,3
          RIJ2 = RIJ2 + (X(K,I1) - X(K,I2))**2
          VIJ2 = VIJ2 + (XDOT(K,I1) - XDOT(K,I2))**2
    5 CONTINUE
      RIJ = SQRT(RIJ2)
      ZMB = BODY(I1) + BODY(I2)
      VDIS = 0.D0
      VESC = 0.D0
      SEMI = 0.D0
      EB = 0.D0
      RSEMI = 0.D0
      IF (RIJ.GT.0.D0) THEN
          VD2 = 2.D0*ZMB/RIJ
          VDIS = SQRT(VD2)*VSTAR
          VESC = SQRT(VD2 + 4.D0)*VSTAR
          SEMI = 2.D0/RIJ - VIJ2/ZMB
          IF (SEMI.NE.0.D0) THEN
              SEMI = 1.D0/SEMI
              EB = -0.5D0*BODY(I1)*BODY(I2)/SEMI
              RSEMI = RIJ/SEMI
          END IF
      END IF
*
*       Record: the line of the earlier versions (the spins are the
*       ones before the merger, in the order of the bodies) and a
*       line with the quantities of the fits, heavier body first.
      WHICH = ' GW recoil:    '
      ZM1 = BODY(I1)*ZMBAR
      ZM2 = BODY(I2)*ZMBAR
      ZM01 = BODY0(I1)*ZMBAR
      ZM02 = BODY0(I2)*ZMBAR
      ICASE = 2
*       Spin angular momenta in N-body units (SPNFAC to Msun Rsun**2/Myr).
      XJSPIN1 = AS1*BODY(I1)**2/CLIGHT
      XJSPIN2 = AS2*BODY(I2)**2/CLIGHT
      IF (rank.eq.0) THEN
          WRITE (6,310)  WHICH,TTOT,I1,I2,NAME(I1),NAME(I2),
     &        KSTAR(I1),KSTAR(I2),ICASE,
     &        TTOT*TSTAR,ZM01,ZM02,ZM1,ZM2,
     &        AS1,AS2,QR,XJSPIN1,XJSPIN2,SPNFAC,
     &        VKICK,VK(1),VK(2),VK(3),
     &        VESC,VDIS,RSEMI,EB,RIJ,
     &        (X(K,I1)*RBAR,K=1,3),(XDOT(K,I1)*VSTAR,K=1,3),
     &        (X(K,I2)*RBAR,K=1,3),(XDOT(K,I2)*VSTAR,K=1,3)
  310     FORMAT (A15,' TIME[NB] I12 N12 K12 ',
     &        1P,E17.9,4I10,3I4,' TIME[Myr] M012[M*] M12[M*] ',
     &        5E13.5,' ASPN12,QR,XJSPIN12,SPNFAC ',6E13.5,
     &        ' VKICK GW[km/s] (V,vx,vy,vz)',4E13.5,
     &        ' VESC[km/s] VDIS[km/s] R/SEMI EB R ',5E13.5,
     &        ' X1(1:3)[pc] V1(1:3)[km/s] X2(1:3)[pc] V2(1:3)[km/s] ',
     &        12E13.5)
          WRITE (6,320)  TTOT,NAME(IH),NAME(IL),KSTAR(IH),KSTAR(IL),
     &        IPATH,KOPT,bhspinfl,ZMH,ZML,CHI1,CHI2,
     &        CTH1,CTH2,DPHI,PHASE,QR,ETA,
     &        VM,VPERP,VPAR,VFIT,VKICK,ZMF,CHIF,DMGW*ZMBAR
  320     FORMAT (' GW remnant:    TIME[NB] NAM12 K12 ',
     &        1P,E17.9,2I10,2I4,' PATH KICKTYPE BHSPINFL ',3I4,
     &        ' M12[M*] ',2E15.7,' CHI12 ',2E13.5,
     &        ' COSTH12 DPHI PHASE ',4E13.5,' Q ETA ',2E13.5,
     &        ' VM VPERP VPAR VFIT VKICK[km/s] ',5E13.5,
     &        ' MF[M*] CHIF DM[M*] ',E15.7,2E13.5)
          NBKICK = NBKICK + 1
      END IF
*
*       Spin of the remnant on both bodies (one of them becomes the
*       ghost of the merger in the calling routine).
      ASPN(I1) = CHIF
      ASPN(I2) = CHIF
*
*       Add the kick to both bodies and book the kinetic energy.
      DETMP = 0.D0
      I = I2
      VI2 = 0.D0
      VF2 = 0.D0
      DO 10 K = 1,3
          VI2 = VI2 + XDOT(K,I)**2
          XDOT(K,I) = XDOT(K,I) + VK(K)/VSTAR
          X0DOT(K,I) = XDOT(K,I)
          VF2 = VF2 + XDOT(K,I)**2
   10 CONTINUE
      DETMP = DETMP - 0.5D0*BODY(I)*(VF2 - VI2)
      I = I1
      VI2 = 0.D0
      VF2 = 0.D0
      DO 11 K = 1,3
          VI2 = VI2 + XDOT(K,I)**2
          XDOT(K,I) = XDOT(K,I) + VK(K)/VSTAR
          X0DOT(K,I) = XDOT(K,I)
          VF2 = VF2 + XDOT(K,I)**2
   11 CONTINUE
      DETMP = DETMP - 0.5D0*BODY(I)*(VF2 - VI2)
      ECDOT = ECDOT + DETMP
*
      NKICK = NKICK + 1
*
      RETURN
*
      END


      REAL*8 FUNCTION KGWMAS(ZM1,ZM2,CHI1,CHI2)
*
*
*       Remnant mass of two black holes with aligned spins.
*       ----------------------------------------------------
*
*       Jimenez-Forteza et al. 2017, PRD 95, 064024 (UIB2016 v2):
*       radiated energy of Eq. (28) with the coefficients of Tables
*       VII-X at the precision of LALSuite (nrutils.py).
*       ZM1 >= ZM2 in any one unit, CHI1 and CHI2 the dimensionless
*       spin components along the orbital angular momentum, CHI1 of
*       the heavier hole. Returns the remnant mass in that unit.
*
      IMPLICIT REAL*8 (A-H,O-Z)
      REAL*8  B10,B20,B30,B50,A2,A3,A4,B1,B2,B3,B5
      REAL*8  F10,F11,F20,F21,F30,F31,F50,F51
      REAL*8  D10,D11,D20,D30,D31
      PARAMETER (B10=0.346D0,B20=0.211D0,B30=0.128D0,B50=-0.212D0)
      PARAMETER (A2=0.5609904135313374D0,A3=-0.84667563764404D0,
     &           A4=3.145145224278187D0)
      PARAMETER (B1=-0.2091189048177395D0,B2=-0.19709136361080587D0,
     &           B3=-0.1588185739358418D0,B5=2.9852925538232014D0)
      PARAMETER (F20=4.271313308472851D0,F30=31.08987570280556D0,
     &           F50=1.5673498395263061D0,F10=1.8083565298668276D0,
     &           F21=0.D0)
      PARAMETER (D10=-0.09803730445895877D0,D11=-3.2283713377939134D0,
     &           D20=0.01118530335431078D0,D30=-0.01978238971523653D0,
     &           D31=-4.91667749015812D0)
      PARAMETER (F11=15.738082204419655D0,F31=-243.6299258830685D0,
     &           F51=-0.5808669012986468D0)
*
*
      ZM = ZM1 + ZM2
      ETA = MIN(ZM1*ZM2/ZM**2,0.25D0)
      ETA2 = ETA*ETA
      ETA3 = ETA2*ETA
      ETA4 = ETA2*ETA2
*       Effective spin, spin difference and sqrt(1 - 4 eta).
      SHAT = (CHI1*ZM1**2 + CHI2*ZM2**2)/(ZM1**2 + ZM2**2)
      DCHI = CHI1 - CHI2
      S14 = SQRT(MAX(1.D0 - 4.D0*ETA,0.D0))
*
      E0 = (1.D0 - 2.D0/3.D0*SQRT(2.D0))*ETA + A2*ETA2 + A3*ETA3 +
     &     A4*ETA4
      E1 = B10*B1*SHAT*(F10 + F11*ETA +
     &     (16.D0 - 16.D0*F10 - 4.D0*F11)*ETA2)
      E2 = B20*B2*SHAT**2*(F20 + F21*ETA +
     &     (16.D0 - 16.D0*F20 - 4.D0*F21)*ETA2)
      E3 = B30*B3*SHAT**3*(F30 + F31*ETA +
     &     (16.D0 - 16.D0*F30 - 4.D0*F31)*ETA2)
      E5 = B50*B5*SHAT*(F50 + F51*ETA +
     &     (16.D0 - 16.D0*F50 - 4.D0*F51)*ETA2)
      ERAD = E0*(1.D0 + E1 + E2 + E3)/(1.D0 + E5) +
     &       D10*S14*ETA2*(1.D0 + D11*ETA)*DCHI +
     &       D30*SHAT*S14*ETA*(1.D0 + D31*ETA)*DCHI +
     &       D20*ETA3*DCHI**2
      KGWMAS = ZM*(1.D0 - ERAD)
*
      RETURN
*
      END


      REAL*8 FUNCTION KGWSPN(Q,CHI1,CHI2,CTH1,CTH2,CT12)
*
*
*       Remnant spin of two black holes with generic spins.
*       ----------------------------------------------------
*
*       Hofmann, Barausse & Rezzolla 2016, ApJ 825, L19: Eq. (16)
*       with n_M = 3, n_J = 4 (their Table of coefficients) and the
*       angles of Eq. (18). The paper fits the angle correction
*       0.024 with its n_M = 1, n_J = 2 coefficients; its use with
*       the larger table is a choice made here (it moves the spin
*       by at most the scatter of the fit, 0.006).
*       Q = m2/m1 <= 1, CHI1 the spin magnitude of the heavier hole,
*       CTH1, CTH2 the cosines of the angles between the spins and
*       the orbital angular momentum, CT12 the cosine of the angle
*       between the spins. Returns the dimensionless spin magnitude.
*
      IMPLICIT REAL*8 (A-H,O-Z)
      REAL*8  HK(4,5),XI
      PARAMETER (XI=0.474046D0)
      SAVE  HK
*       HK(I,J) multiplies eta**I * a_eff**(J-1); HK(1,1) follows
*       from the spin 0.68646 of equal masses without spin.
      DATA  ((HK(I,J),J=1,5),I=1,4) /
     &    0.D0,      3.39221D0,  4.48865D0, -5.77101D0, -13.0459D0,
     &    35.1278D0, -72.9336D0, -86.0036D0, 93.7371D0,  200.975D0,
     &   -146.822D0, 387.184D0,  447.009D0, -467.383D0, -884.339D0,
     &    223.911D0, -648.502D0, -697.177D0, 753.738D0,  1166.89D0 /
*
*
      HK(1,1) = 16.D0*(0.68646D0 - HK(2,1)/64.D0 - HK(3,1)/256.D0 -
     &          HK(4,1)/1024.D0 - 0.5D0*SQRT(3.D0))
      ETA = Q/(1.D0 + Q)**2
*       Angles with the correction of Eq. (18).
      TH1 = ACOS(MIN(MAX(CTH1,-1.D0),1.D0))
      TH2 = ACOS(MIN(MAX(CTH2,-1.D0),1.D0))
      C1 = COS(TH1 + 0.024D0*SIN(TH1))
      C2 = COS(TH2 + 0.024D0*SIN(TH2))
      ATOT = (CHI1*C1 + CHI2*C2*Q**2)/(1.D0 + Q)**2
      AEFF = ATOT + XI*ETA*(CHI1*C1 + CHI2*C2)
      AEFF = MIN(MAX(AEFF,-1.D0),1.D0)
*       Energy and angular momentum at the innermost stable orbit.
      Z1 = 1.D0 + (1.D0 - AEFF**2)**(1.D0/3.D0)*
     &     ((1.D0 + AEFF)**(1.D0/3.D0) + (1.D0 - AEFF)**(1.D0/3.D0))
      Z2 = SQRT(3.D0*AEFF**2 + Z1**2)
      RISCO = 3.D0 + Z2 - SIGN(1.D0,AEFF)*
     &        SQRT(MAX((3.D0 - Z1)*(3.D0 + Z1 + 2.D0*Z2),0.D0))
      EISCO = SQRT(1.D0 - 2.D0/(3.D0*RISCO))
      ZLISCO = 2.D0/(3.D0*SQRT(3.D0))*
     &         (1.D0 + 2.D0*SQRT(3.D0*RISCO - 2.D0))
      SK = 0.D0
      DO 20 I = 1,4
          DO 10 J = 1,5
              SK = SK + HK(I,J)*ETA**I*AEFF**(J-1)
   10     CONTINUE
   20 CONTINUE
      ELL = ABS(ZLISCO - 2.D0*ATOT*(EISCO - 1.D0) + SK)
      CHIF = CHI1**2 + CHI2**2*Q**4 + 2.D0*CHI1*CHI2*Q**2*CT12 +
     &       2.D0*(CHI1*C1 + CHI2*Q**2*C2)*ELL*Q + (ELL*Q)**2
      CHIF = SQRT(MAX(CHIF,0.D0))/(1.D0 + Q)**2
      KGWSPN = MIN(CHIF,1.D0)
*
      RETURN
*
      END
