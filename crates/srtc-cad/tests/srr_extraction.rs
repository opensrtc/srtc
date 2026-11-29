//! Part-21 extraction must follow SHAPE_REPRESENTATION_RELATIONSHIP geometry
//! attachments (ST-Developer / CONFIG_CONTROL_DESIGN exports give the SDR a
//! bare placement-only SHAPE_REPRESENTATION and hang the B-rep off an SRR that
//! points AT it — a plain downward closure never reaches the geometry; the
//! Scania-8x4 regression: 185/188 parts extracted as empty stubs), while NOT
//! following SRRs owned by CONTEXT_DEPENDENT_SHAPE_REPRESENTATION (those are
//! assembly placements — following them would drag sibling geometry into
//! every part).

use std::path::Path;

use srtc_cad::assembly::extract_part_step;
use srtc_cad::part21::scan;

/// Minimal file with the ST-Developer pattern: SDR #1 → bare SR #3 (placement
/// only); geometry rep #6 attached via SRR #5(#3,#6); sibling rep #8 linked by
/// SRR #10(#3,#8) that is owned by CDSR #11 and must stay out.
const FIXTURE: &str = "ISO-10303-21;
HEADER;
FILE_DESCRIPTION((''),'2;1');
FILE_NAME('srr_fixture','',(''),(''),'','','');
FILE_SCHEMA(('CONFIG_CONTROL_DESIGN'));
ENDSEC;
DATA;
#1=SHAPE_DEFINITION_REPRESENTATION(#2,#3);
#2=PRODUCT_DEFINITION_SHAPE('',$,#20);
#3=SHAPE_REPRESENTATION('',(#4),#15);
#4=AXIS2_PLACEMENT_3D('placement',#16,#17,#18);
#5=SHAPE_REPRESENTATION_RELATIONSHIP('SRR','None',#3,#6);
#6=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#7),#15);
#7=CARTESIAN_POINT('geometry_marker',(1.,2.,3.));
#8=SHAPE_REPRESENTATION('sibling',(#9),#15);
#9=CARTESIAN_POINT('sibling_marker',(4.,5.,6.));
#10=SHAPE_REPRESENTATION_RELATIONSHIP('','',#3,#8);
#11=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#10,#12);
#12=PRODUCT_DEFINITION_SHAPE('',$,#21);
#15=(
GEOMETRIC_REPRESENTATION_CONTEXT(3)
REPRESENTATION_CONTEXT('','3D')
);
#16=CARTESIAN_POINT('',(0.,0.,0.));
#17=DIRECTION('',(0.,0.,1.));
#18=DIRECTION('',(1.,0.,0.));
#20=PRODUCT_DEFINITION('part','part',#22,#23);
#21=NEXT_ASSEMBLY_USAGE_OCCURRENCE('','','',#20,#20,$);
#22=PRODUCT_DEFINITION_FORMATION('0',$,#24);
#23=DESIGN_CONTEXT('part definition',#25,'design');
#24=PRODUCT('part','part','',(#26));
#25=APPLICATION_CONTEXT('test');
#26=MECHANICAL_CONTEXT('part definition',#25,'mechanical');
ENDSEC;
END-ISO-10303-21;
";

#[test]
fn extraction_follows_srr_geometry_attachments_only() {
    let dir = tempfile::tempdir().expect("tempdir");
    let src = dir.path().join("fixture.step");
    std::fs::write(&src, FIXTURE).unwrap();

    let index = scan(Path::new(&src)).expect("scan fixture");
    let out = dir.path().join("part.step");
    extract_part_step(&src, &index, 1, "part", &out).expect("extract");

    let text = std::fs::read_to_string(&out).unwrap();
    assert!(
        text.contains("geometry_marker"),
        "SRR-attached geometry representation missing from the extracted part:\n{text}"
    );
    assert!(
        text.contains("ADVANCED_BREP_SHAPE_REPRESENTATION"),
        "geometry representation record missing:\n{text}"
    );
    assert!(
        !text.contains("sibling_marker"),
        "CDSR-owned SRR was followed — sibling geometry leaked into the part:\n{text}"
    );
}
