"""Diamond colour centres (NV-like). Host composition: carbon."""

from __future__ import annotations

from alphaqchip.architectures.base import BuildInfo, _Params, register_builder
from alphaqchip.architectures.defects import DefectBlock, HostBlock, defect_site_materials
from alphaqchip.architectures.spin_site import SiteMaterials, SpinSiteParams, build_spin_site
from alphaqchip.core.enums import ArchitectureFamily
from alphaqchip.core.models import Candidate

BUILDER = "diamond_color_center_site"


class DiamondMaterialBlock(_Params):
    host: HostBlock = HostBlock()
    defect: DefectBlock = DefectBlock(label="NV-")


class DiamondSiteParams(SpinSiteParams, DiamondMaterialBlock):
    pass


def diamond_site_materials(block: DiamondMaterialBlock, *, has_nuclear: bool) -> SiteMaterials:
    return defect_site_materials(
        host_name="diamond",
        polytype=None,
        composition={"C": 1.0},
        host=block.host,
        defect=block.defect,
        has_nuclear=has_nuclear,
    )


@register_builder(
    BUILDER,
    ArchitectureFamily.DIAMOND_COLOR_CENTER,
    DiamondSiteParams,
    "Diamond colour centre: electron spin (+ optional nuclear memory) per cell, inter-cell link",
)
def build_diamond_site(params: DiamondSiteParams, info: BuildInfo) -> Candidate:
    return build_spin_site(
        params,
        info,
        family=ArchitectureFamily.DIAMOND_COLOR_CENTER,
        builder=BUILDER,
        materials=diamond_site_materials(params, has_nuclear=params.nuclear is not None),
    )
