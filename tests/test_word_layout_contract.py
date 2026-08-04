"""Regression checks for pagination safeguards in the generated Word file."""

from docx import Document
from docx.oxml import OxmlElement

from manuscript.build_plos_docx import (
    add_table,
    harden_document_layout,
)


def test_tables_repeat_headers_and_never_split_rows():
    document = Document()
    add_table(
        document,
        [
            "| Quantity | Status |",
            "|---|---|",
            "| Delta p | Derived |",
            "| q | Latent |",
        ],
    )

    table = document.tables[0]
    assert table.rows[0]._tr.xpath("./w:trPr/w:tblHeader")
    assert all(row._tr.xpath("./w:trPr/w:cantSplit") for row in table.rows)


def test_captions_and_equation_blocks_are_kept_together():
    document = Document()
    table_caption = document.add_paragraph("Table 1. Experimental status.")
    introduction = document.add_paragraph("The reduced dynamics are")
    first_equation = document.add_paragraph()
    first_equation._p.append(OxmlElement("m:oMathPara"))
    second_equation = document.add_paragraph()
    second_equation._p.append(OxmlElement("m:oMathPara"))
    following_text = document.add_paragraph("where all quantities are normalized.")
    figure_caption = document.add_paragraph("Fig 6. Prospective analysis.")

    harden_document_layout(document)

    assert table_caption.paragraph_format.keep_together is True
    assert table_caption.paragraph_format.keep_with_next is True
    assert introduction.paragraph_format.keep_with_next is True
    assert first_equation.paragraph_format.keep_together is True
    assert first_equation.paragraph_format.keep_with_next is True
    assert second_equation.paragraph_format.keep_together is True
    assert second_equation.paragraph_format.keep_with_next is None
    assert following_text.paragraph_format.keep_with_next is None
    assert figure_caption.paragraph_format.keep_together is True
    assert figure_caption.paragraph_format.keep_with_next is None
