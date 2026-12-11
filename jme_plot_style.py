"""CMS plot formatting shared by the JME review plots."""

from plotter import lumi_label, set_readable_cms_style


def cms_root():
    import ROOT

    ROOT.gROOT.SetBatch(True)
    set_readable_cms_style(ROOT)
    return ROOT


def draw_header(ROOT, pad, era, subtitle, lumi_pb):
    """Use the AN's CMS and luminosity typography in single and divided pads."""
    pad.cd()
    left, right = pad.GetLeftMargin(), 1 - pad.GetRightMargin()
    latex = ROOT.TLatex()
    latex.SetNDC(True)
    latex.SetTextFont(61)
    latex.SetTextSize(0.055)
    latex.DrawLatex(left, 0.925, "CMS")
    latex.SetTextFont(52)
    latex.SetTextSize(0.040)
    latex.DrawLatex(left + 0.11, 0.925, "Preliminary")
    latex.SetTextFont(42)
    latex.SetTextAlign(31)
    latex.DrawLatex(right, 0.925, lumi_label(era, lumi_pb) if era else "Simulation")
    latex.SetTextAlign(11)
    latex.SetTextSize(0.037)
    latex.DrawLatex(left + 0.025, 0.86, subtitle)
    return latex


def draw_y_title(ROOT, pad, title, size=0.045):
    """Centre the rotated title in the frame height and keep it inside the pad."""
    pad.cd()
    latex = ROOT.TLatex()
    latex.SetNDC(True)
    latex.SetTextFont(42)
    latex.SetTextSize(size)
    latex.SetTextAlign(22)
    latex.SetTextAngle(90)
    centre = (1 + pad.GetBottomMargin() - pad.GetTopMargin()) / 2
    latex.DrawLatex(0.035, centre, title)
    return latex
