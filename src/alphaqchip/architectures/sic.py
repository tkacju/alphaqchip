"""Silicon-carbide defect spins (e.g. V_Si in 4H-SiC, divacancies). Host: Si0.5 C0.5."""

from __future__ import annotations

from alphaqchip.architectures.base import BuildInfo, _Params, register_builder
from alphaqchip.architectures.defects import DefectBlock, HostBlock, defect_site_materials
from alphaqchip.architectures.spin_site import (
    SiteBlock,
    SiteMaterials,
    SpinSiteParams,
    build_spin_site,
)
from alphaqchip.core.enums import ArchitectureFamily
from alphaqchip.core.models import Candidate

BUILDER = "sic_defect_site"


class SicMaterialBlock(_Params):
    polytype: str = "4H"
    host: HostBlock = HostBlock()
    defect: DefectBlock = DefectBlock(label="V_Si-")


class SicSiteBlock(SiteBlock, SicMaterialBlock):
    pass


class SicSiteParams(SpinSiteParams, SicMaterialBlock):
    pass


def sic_site_materials(block: SicMaterialBlock, *, has_nuclear: bool) -> SiteMaterials:
    return defect_site_materials(
        host_name=f"{block.polytype}-SiC",
        polytype=block.polytype,
        composition={"Si": 0.5, "C": 0.5},
        host=block.host,
        defect=block.defect,
        has_nuclear=has_nuclear,
    )


@register_builder(
    BUILDER,
    ArchitectureFamily.SIC_DEFECT,
    SicSiteParams,
    "SiC defect: electron spin (+ optional 29Si/13C memory) per cell, inter-cell link",
)
def build_sic_site(params: SicSiteParams, info: BuildInfo) -> Candidate:
    return build_spin_site(
        params,
        info,
        family=ArchitectureFamily.SIC_DEFECT,
        builder=BUILDER,
        materials=sic_site_materials(params, has_nuclear=params.nuclear is not None),
    )
