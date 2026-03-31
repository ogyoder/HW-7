#region imports
import sys
from PyQt5.QtWidgets import QWidget, QApplication
from pyXSteam.XSteam import XSteam
from scipy.optimize import fsolve

from ThermoStateCalc import Ui__frm_StateCalculator
from UnitConversion import UC
#endregion


# ============================================================
#  THERMODYNAMIC SUPPORT CLASSES
# ============================================================

class thermoSatProps:
    """
    Computes saturated liquid/vapor properties at a given pressure.
    """
    def __init__(self, p=None, t=None, SI=True):
        self.steamTable = XSteam(XSteam.UNIT_SYSTEM_MKS if SI else XSteam.UNIT_SYSTEM_FLS)
        if p is not None:
            self.getSatProps(p, SI)
        elif t is not None:
            p_sat = self.steamTable.psat_t(t)
            self.getSatProps(p_sat, SI)

    def getSatProps(self, p, SI=True):
        self.steamTable = XSteam(XSteam.UNIT_SYSTEM_MKS if SI else XSteam.UNIT_SYSTEM_FLS)
        self.pSat = p
        self.tSat = self.steamTable.tsat_p(p)
        self.vf = self.steamTable.vL_p(p)
        self.vg = self.steamTable.vV_p(p)
        self.hf = self.steamTable.hL_p(p)
        self.hg = self.steamTable.hV_p(p)
        self.uf = self.steamTable.uL_p(p)
        self.ug = self.steamTable.uV_p(p)
        self.sf = self.steamTable.sL_p(p)
        self.sg = self.steamTable.sV_p(p)
        self.vgf = self.vg - self.vf
        self.hgf = self.hg - self.hf
        self.sgf = self.sg - self.sf
        self.ugf = self.ug - self.uf


class thermoState:
    """
    Represents a thermodynamic state defined by two independent properties.
    Provides full property evaluation using XSteam.
    """

    def __init__(self, p=None, t=None, v=None, u=None, h=None, s=None, x=None):
        self.steamTable = XSteam(XSteam.UNIT_SYSTEM_MKS)
        self.region = "unknown"
        self.p = p
        self.t = t
        self.v = v
        self.u = u
        self.h = h
        self.s = s
        self.x = x

    # ---------------------------
    # Helper methods
    # ---------------------------
    def clamp(self, x, low, high):
        """Clamp x to [low, high]."""
        return max(low, min(high, x))

    def between(self, x, low, high):
        """Return True if x is between low and high inclusive."""
        return low <= x <= high

    # ---------------------------
    # Compute full properties
    # ---------------------------
    def computeProperties(self):
        """Compute u, h, s, v, x from p and t or p and x."""
        if self.region == "two-phase":
            uf = self.steamTable.uL_p(self.p)
            ug = self.steamTable.uV_p(self.p)
            hf = self.steamTable.hL_p(self.p)
            hg = self.steamTable.hV_p(self.p)
            sf = self.steamTable.sL_p(self.p)
            sg = self.steamTable.sV_p(self.p)
            vf = self.steamTable.vL_p(self.p)
            vg = self.steamTable.vV_p(self.p)

            self.u = uf + self.x * (ug - uf)
            self.h = hf + self.x * (hg - hf)
            self.s = sf + self.x * (sg - sf)
            self.v = vf + self.x * (vg - vf)

        else:
            self.u = self.steamTable.u_pt(self.p, self.t)
            self.h = self.steamTable.h_pt(self.p, self.t)
            self.s = self.steamTable.s_pt(self.p, self.t)
            self.v = self.steamTable.v_pt(self.p, self.t)
            self.x = 1.0 if self.region == "super-heated vapor" else 0.0

    # ---------------------------
    # Set state from two properties
    # ---------------------------
    def setState(self, stProp1, stProp2, stPropVal1, stPropVal2, SI=True):
        """
        Determine the thermodynamic state from two independent properties.
        Handles combinations involving p, T, v, u, h, s, x.
        """
        self.steamTable = XSteam(XSteam.UNIT_SYSTEM_MKS if SI else XSteam.UNIT_SYSTEM_FLS)

        # Normalize keys
        SP = [stProp1.lower(), stProp2.lower()]
        f1 = float(stPropVal1)
        f2 = float(stPropVal2)

        # ---------------------------
        # CASES WITH PRESSURE
        # ---------------------------
        if SP[0] == 'p' or SP[1] == 'p':
            oFlip = SP[0] != 'p'
            SP1 = SP[0] if oFlip else SP[1]
            self.p = f1 if not oFlip else f2
            tSat = self.steamTable.tsat_p(self.p)

            # p-T
            if SP1 == 't':
                self.t = f2 if not oFlip else f1
                if abs(self.t - tSat) < 1e-3:
                    self.region = "two-phase"
                    self.x = 0.5
                elif self.t < tSat:
                    self.region = "sub-cooled liquid"
                else:
                    self.region = "super-heated vapor"

            # p-v
            elif SP1 == 'v':
                self.v = f2 if not oFlip else f1
                vf = self.steamTable.vL_p(self.p)
                vg = self.steamTable.vV_p(self.p)
                if self.v < vf or self.v > vg:
                    self.region = "sub-cooled liquid" if self.v < vf else "super-heated vapor"
                    fn = lambda T: self.v - self.steamTable.v_pt(self.p, T)
                    self.t = fsolve(fn, [tSat])[0]
                else:
                    self.region = "two-phase"
                    self.x = (self.v - vf) / (vg - vf)
                    self.t = tSat

            # p-u
            elif SP1 == 'u':
                self.u = f2 if not oFlip else f1
                uf = self.steamTable.uL_p(self.p)
                ug = self.steamTable.uV_p(self.p)
                if self.u < uf or self.u > ug:
                    self.region = "sub-cooled liquid" if self.u < uf else "super-heated vapor"
                    fn = lambda T: self.u - self.steamTable.u_pt(self.p, T)
                    self.t = fsolve(fn, [tSat])[0]
                else:
                    self.region = "two-phase"
                    self.x = (self.u - uf) / (ug - uf)
                    self.t = tSat

            # p-h
            elif SP1 == 'h':
                self.h = f2 if oFlip else f1
                hf = self.steamTable.hL_p(self.p)
                hg = self.steamTable.hV_p(self.p)
                if self.h < hf or self.h > hg:
                    self.region = "sub-cooled liquid" if self.h < hf else "super-heated vapor"
                    self.t = self.steamTable.t_ph(self.p, self.h)
                else:
                    self.region = "two-phase"
                    self.x = (self.h - hf) / (hg - hf)
                    self.t = tSat

            # p-s
            elif SP1 == 's':
                self.s = f2 if oFlip else f1
                sf = self.steamTable.sL_p(self.p)
                sg = self.steamTable.sV_p(self.p)
                if self.s < sf or self.s > sg:
                    self.region = "sub-cooled liquid" if self.s < sf else "super-heated vapor"
                    self.t = self.steamTable.t_ps(self.p, self.s)
                else:
                    self.region = "two-phase"
                    self.x = (self.s - sf) / (sg - sf)
                    self.t = tSat

            # p-x
            elif SP1 == 'x':
                self.region = "two-phase"
                self.x = f2 if oFlip else f1
                self.x = self.clamp(self.x, 0, 1)
                self.t = tSat

        # ---------------------------
        # CASES WITH TEMPERATURE
        # ---------------------------
        elif SP[0] == 't' or SP[1] == 't':
            oFlip = SP[0] != 't'
            SP1 = SP[0] if oFlip else SP[1]
            self.t = f1 if not oFlip else f2
            pSat = self.steamTable.psat_t(self.t)

            # T-v
            if SP1 == 'v':
                self.v = f2 if oFlip else f1
                vf = self.steamTable.vL_p(pSat)
                vg = self.steamTable.vV_p(pSat)
                if self.v < vf or self.v > vg:
                    self.region = "sub-cooled liquid" if self.v < vf else "super-heated vapor"
                    fn = lambda P: self.v - self.steamTable.v_pt(P, self.t)
                    self.p = fsolve(fn, [pSat])[0]
                else:
                    self.region = "two-phase"
                    self.x = (self.v - vf) / (vg - vf)
                    self.p = pSat

            # T-u
            elif SP1 == 'u':
                self.u = f2 if oFlip else f1
                uf = self.steamTable.uL_p(pSat)
                ug = self.steamTable.uV_p(pSat)
                if self.u < uf or self.u > ug:
                    self.region = "sub-cooled liquid" if self.u < uf else "super-heated vapor"
                    fn = lambda P: self.u - self.steamTable.u_pt(P, self.t)
                    self.p = fsolve(fn, [pSat])[0]
                else:
                    self.region = "two-phase"
                    self.x = (self.u - uf) / (ug - uf)
                    self.p = pSat

            # T-h
            elif SP1 == 'h':
                self.h = f2 if oFlip else f1
                hf = self.steamTable.hL_p(pSat)
                hg = self.steamTable.hV_p(pSat)
                if self.h < hf or self.h > hg:
                    self.region = "sub-cooled liquid" if self.h < hf else "super-heated vapor"
                    self.p = self.steamTable.p_th(self.t, self.h)
                else:
                    self.region = "two-phase"
                    self.x = (self.h - hf) / (hg - hf)
                    self.p = pSat

            # T-s
            elif SP1 == 's':
                self.s = f2 if oFlip else f1
                sf = self.steamTable.sL_p(pSat)
                sg = self.steamTable.sV_p(pSat)
                if self.s < sf or self.s > sg:
                    self.region = "sub-cooled liquid" if self.s < sf else "super-heated vapor"
                    self.p = self.steamTable.p_ts(self.t, self.s)
                else:
                    self.region = "two-phase"
                    self.x = (self.s - sf) / (sg - sf)
                    self.p = pSat

            # T-x
            elif SP1 == 'x':
                self.x = f2 if oFlip else f1
                self.x = self.clamp(self.x, 0, 1)
                self.region = "two-phase"
                self.p = pSat

        # ---------------------------
        # Finish by computing full properties
        # ---------------------------
        self.computeProperties()

    # ---------------------------
    # Subtraction operator for Δ
    # ---------------------------
    def __sub__(self, other):
        """
        Compute property differences between two states.
        Returns a new thermoState containing Δ values.
        """
        delta = thermoState()
        delta.p = self.p - other.p
        delta.t = self.t - other.t
        delta.h = self.h - other.h
        delta.u = self.u - other.u
        delta.s = self.s - other.s
        delta.v = self.v - other.v
        delta.x = self.x - other.x
        return delta


# ============================================================
#  MAIN WINDOW CLASS
# ============================================================

class main_window(QWidget, Ui__frm_StateCalculator):
    """
    Main GUI window controlling the two‑state workflow.
    """

    def __init__(self):
        super().__init__()
        self.setupUi(self)
        self.SetupSlotsAndSignals()

        self.steamTable = XSteam(XSteam.UNIT_SYSTEM_MKS)
        self.currentUnits = 'SI'
        self.setUnits()

        # Two‑state workflow tracking
        self.state1 = None
        self.state2 = None
        self.clickCount = 0

        self.show()

    # ---------------------------
    # Connect signals
    # ---------------------------
    def SetupSlotsAndSignals(self):
        """Connect UI widgets to handlers."""
        self._rdo_English.clicked.connect(self.setUnits)
        self._rdo_SI.clicked.connect(self.setUnits)
        self._cmb_Property1.currentIndexChanged.connect(self.setUnits)
        self._cmb_Property2.currentIndexChanged.connect(self.setUnits)
        self._pb_Calculate.clicked.connect(self.calculateProperties)

    # ---------------------------
    # Unit handling
    # ---------------------------
    def setUnits(self):
        """
        Update units labels and convert input values when switching SI/English.
        """
        SI = self._rdo_SI.isChecked()
        newUnits = 'SI' if SI else 'EN'
        unitChange = self.currentUnits != newUnits
        self.currentUnits = newUnits

        # Set unit labels
        if SI:
            self.p_Units = UC.SI_p
            self.t_Units = UC.SI_t
            self.h_Units = UC.SI_h
            self.u_Units = UC.SI_u
            self.s_Units = UC.SI_s
            self.v_Units = UC.SI_v
        else:
            self.p_Units = UC.EN_p
            self.t_Units = UC.EN_t
            self.h_Units = UC.EN_h
            self.u_Units = UC.EN_u
            self.s_Units = UC.EN_s
            self.v_Units = UC.EN_v

        # Read current values
        try:
            val1 = float(self._le_Property1.text())
        except ValueError:
            val1 = 0.0
        try:
            val2 = float(self._le_Property2.text())
        except ValueError:
            val2 = 0.0

        prop1 = self._cmb_Property1.currentText()
        prop2 = self._cmb_Property2.currentText()

        # Convert Property 1
        if 'Pressure' in prop1:
            self._lbl_Property1_Units.setText(self.p_Units)
            if unitChange:
                val1 = val1 * UC.psi_to_bar if SI else val1 * UC.bar_to_psi

        elif 'Temperature' in prop1:
            self._lbl_Property1_Units.setText(self.t_Units)
            if unitChange:
                val1 = UC.F_to_C(val1) if SI else UC.C_to_F(val1)

        elif 'Internal Energy' in prop1:
            self._lbl_Property1_Units.setText(self.u_Units)
            if unitChange:
                val1 = val1 * UC.btuperlb_to_kJperkg if SI else val1 * UC.kJperkg_to_btuperlb

        elif 'Enthalpy' in prop1:
            self._lbl_Property1_Units.setText(self.h_Units)
            if unitChange:
                val1 = val1 * UC.btuperlb_to_kJperkg if SI else val1 * UC.kJperkg_to_btuperlb

        elif 'Entropy' in prop1:
            self._lbl_Property1_Units.setText(self.s_Units)
            if unitChange:
                val1 = val1 * UC.btuperlbF_to_kJperkgC if SI else val1 * UC.kJperkgc_to_btuperlbF

        elif 'Volume' in prop1:
            self._lbl_Property1_Units.setText(self.v_Units)
            if unitChange:
                val1 = val1 * UC.ft3perlb_to_m3perkg if SI else val1 * UC.m3perkg_to_ft3perlb

        elif 'Quality' in prop1:
            self._lbl_Property1_Units.setText("")

        # Convert Property 2
        if 'Pressure' in prop2:
            self._lbl_Property2_Units.setText(self.p_Units)
            if unitChange:
                val2 = val2 * UC.psi_to_bar if SI else val2 * UC.bar_to_psi

        elif 'Temperature' in prop2:
            self._lbl_Property2_Units.setText(self.t_Units)
            if unitChange:
                val2 = UC.F_to_C(val2) if SI else UC.C_to_F(val2)

        elif 'Internal Energy' in prop2:
            self._lbl_Property2_Units.setText(self.u_Units)
            if unitChange:
                val2 = val2 * UC.btuperlb_to_kJperkg if SI else val2 * UC.kJperkg_to_btuperlb

        elif 'Enthalpy' in prop2:
            self._lbl_Property2_Units.setText(self.h_Units)
            if unitChange:
                val2 = val2 * UC.btuperlb_to_kJperkg if SI else val2 * UC.kJperkg_to_btuperlb

        elif 'Entropy' in prop2:
            self._lbl_Property2_Units.setText(self.s_Units)
            if unitChange:
                val2 = val2 * UC.btuperlbF_to_kJperkgC if SI else val2 * UC.kJperkgc_to_btuperlbF

        elif 'Volume' in prop2:
            self._lbl_Property2_Units.setText(self.v_Units)
            if unitChange:
                val2 = val2 * UC.ft3perlb_to_m3perkg if SI else val2 * UC.m3perkg_to_ft3perlb

        elif 'Quality' in prop2:
            self._lbl_Property2_Units.setText("")

        # Write converted values back to the UI
        self._le_Property1.setText(f"{val1:.6g}")
        self._le_Property2.setText(f"{val2:.6g}")

    # ---------------------------
    # Label formatting helpers
    # ---------------------------
    def makeLabel(self, state: thermoState) -> str:
        """
        Build a multi-line string of properties for a single state.
        """
        return (
            f"Region: {state.region}\n"
            f"p = {state.p:.4g} {self.p_Units}\n"
            f"T = {state.t:.4g} {self.t_Units}\n"
            f"v = {state.v:.4g} {self.v_Units}\n"
            f"u = {state.u:.4g} {self.u_Units}\n"
            f"h = {state.h:.4g} {self.h_Units}\n"
            f"s = {state.s:.4g} {self.s_Units}\n"
            f"x = {state.x:.4g}"
        )

    def makeDeltaLabel(self, s1: thermoState, s2: thermoState) -> str:
        """
        Build a multi-line string of property differences between two states.
        """
        d = s2 - s1
        return (
            "STATE CHANGE (Δ = State2 − State1)\n"
            f"Δp = {d.p:.4g} {self.p_Units}\n"
            f"ΔT = {d.t:.4g} {self.t_Units}\n"
            f"Δv = {d.v:.4g} {self.v_Units}\n"
            f"Δu = {d.u:.4g} {self.u_Units}\n"
            f"Δh = {d.h:.4g} {self.h_Units}\n"
            f"Δs = {d.s:.4g} {self.s_Units}\n"
            f"Δx = {d.x:.4g}"
        )

    # ---------------------------
    # Main calculation workflow
    # ---------------------------
    def calculateProperties(self):
        """
        Handles the two‑state workflow:
        1st click → compute and store State 1
        2nd click → compute State 2 and Δ
        3rd click → reset and start over
        """
        SI = self._rdo_SI.isChecked()

        # Read inputs from your existing UI
        sp1 = self._cmb_Property1.currentText()
        sp2 = self._cmb_Property2.currentText()

        try:
            val1 = float(self._le_Property1.text())
            val2 = float(self._le_Property2.text())
        except ValueError:
            self._lbl_Warning.setText("Please enter numeric values for both properties.")
            return

        # Convert combo text to property keys ('p','t','h','u','s','v','x')
        key1 = sp1[sp1.find("(")+1 : sp1.find(")")].lower()
        key2 = sp2[sp2.find("(")+1 : sp2.find(")")].lower()

        # Prevent duplicate property selection
        if key1 == key2:
            self._lbl_Warning.setText("You cannot specify the same property twice.")
            return
        else:
            self._lbl_Warning.setText("")

        # --- CLICK 1: Compute State 1 ---
        if self.clickCount == 0:
            self.state1 = thermoState()
            self.state1.setState(key1, key2, val1, val2, SI)

            # Display State 1
            self._lbl_State.setText("State 1 stored. Enter State 2.")
            self._lbl_StateProperties.setText(self.makeLabel(self.state1))
            self._lbl_SatLiqProps.setText("")
            self._lbl_SatVapProps.setText("")

            self.clickCount = 1
            return

        # --- CLICK 2: Compute State 2 + Δ ---
        if self.clickCount == 1:
            self.state2 = thermoState()
            self.state2.setState(key1, key2, val1, val2, SI)

            # Compute Δ
            delta = self.state2 - self.state1  # noqa: F841 (used in makeDeltaLabel)

            # Display State 2 and Δ
            self._lbl_State.setText("State 2 computed. Δ shown below.")
            self._lbl_SatLiqProps.setText(self.makeLabel(self.state2))
            self._lbl_SatVapProps.setText(self.makeDeltaLabel(self.state1, self.state2))

            self.clickCount = 2
            return

        # --- CLICK 3: Reset ---
        if self.clickCount == 2:
            self.state1 = None
            self.state2 = None
            self.clickCount = 0

            self._lbl_State.setText("Ready for State 1.")
            self._lbl_StateProperties.setText("")
            self._lbl_SatLiqProps.setText("")
            self._lbl_SatVapProps.setText("")
            self._lbl_Warning.setText("")
            return


# ============================================================
#  MAIN ENTRY POINT
# ============================================================

if __name__ == "__main__":
    app = QApplication(sys.argv)
    main_win = main_window()
    sys.exit(app.exec_())
