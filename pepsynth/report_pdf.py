"""Two-pass clickable ReportLab PDF builder for the pepsynth technical report."""

from __future__ import annotations

import html
import re
from pathlib import Path

from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER, TA_JUSTIFY, TA_LEFT, TA_RIGHT
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import inch
from reportlab.lib.utils import ImageReader
from reportlab.platypus import (
    Flowable,
    HRFlowable,
    Image,
    KeepTogether,
    PageBreak,
    Paragraph,
    Preformatted,
    SimpleDocTemplate,
    Spacer,
    Table,
    TableStyle,
)

from .version import __version__

NAVY = colors.HexColor("#1b365d")
TEAL = colors.HexColor("#0f766e")
SLATE = colors.HexColor("#475569")
DARK_TEXT = colors.HexColor("#1e293b")
BORDER_LIGHT = colors.HexColor("#cbd5e1")
ROW_ALT = colors.HexColor("#f8fafc")
CALLOUT_BG = colors.HexColor("#f0fdfa")
CODE_BG = colors.HexColor("#f1f5f9")
HEADER_BG = colors.HexColor("#1b365d")

CONTENT_WIDTH = 6.7 * inch


class SectionHeading(Paragraph):
    """Bookmark the actual paragraph only after ReportLab places it."""

    def __init__(self, title: str, style: ParagraphStyle, level: int):
        super().__init__(html.escape(title), style)
        self.anchor = _slugify(title)
        self.title = title
        self.level = level


class ReportDocTemplate(SimpleDocTemplate):
    """Two-pass SimpleDocTemplate recording exact section page numbers & PDF outlines."""

    def __init__(self, filename: str, page_map: dict[str, int], report_date: str, **kwargs) -> None:
        super().__init__(filename, **kwargs)
        self.page_map = page_map
        self.report_date = report_date

    def afterFlowable(self, flowable: Flowable) -> None:
        if isinstance(flowable, SectionHeading):
            self.canv.bookmarkPage(flowable.anchor)
            self.canv.addOutlineEntry(flowable.title, flowable.anchor, level=flowable.level, closed=False)
            self.page_map[flowable.anchor] = self.page


def _slugify(text: str) -> str:
    slug = re.sub(r"[^a-z0-9]+", "-", text.lower()).strip("-")
    return slug or "section"


def _format_inline_md(text: str) -> str:
    """Convert Markdown bold (**...**) safely to ReportLab XML without touching single '*'."""
    escaped = html.escape(text, quote=False)
    # Only convert double-asterisk bold; never touch single asterisks (e.g., HLA-B*08:01 or * p-values)
    escaped = re.sub(r"\*\*([^*]+?)\*\*", r"<b>\1</b>", escaped)
    return escaped


def _build_styles() -> dict[str, ParagraphStyle]:
    base = getSampleStyleSheet()
    return {
        "title": ParagraphStyle(
            "ReportTitle",
            parent=base["Title"],
            fontName="Times-Bold",
            fontSize=19.5,
            leading=24,
            textColor=NAVY,
            alignment=TA_LEFT,
            spaceAfter=6,
        ),
        "subtitle": ParagraphStyle(
            "ReportSubtitle",
            parent=base["Normal"],
            fontName="Times-Roman",
            fontSize=10.5,
            leading=14,
            textColor=TEAL,
            spaceAfter=12,
        ),
        "h2": ParagraphStyle(
            "SectionH2",
            parent=base["Heading2"],
            fontName="Times-Bold",
            fontSize=13.5,
            leading=17,
            textColor=NAVY,
            spaceBefore=14,
            spaceAfter=6,
            keepWithNext=True,
        ),
        "h3": ParagraphStyle(
            "SectionH3",
            parent=base["Heading3"],
            fontName="Times-Bold",
            fontSize=11.0,
            leading=14.5,
            textColor=TEAL,
            spaceBefore=10,
            spaceAfter=4,
            keepWithNext=True,
        ),
        "body": ParagraphStyle(
            "BodyText",
            parent=base["Normal"],
            fontName="Times-Roman",
            fontSize=9.8,
            leading=13.8,
            textColor=DARK_TEXT,
            alignment=TA_JUSTIFY,
            spaceAfter=6,
        ),
        "bullet": ParagraphStyle(
            "BulletText",
            parent=base["Normal"],
            fontName="Times-Roman",
            fontSize=9.6,
            leading=13.4,
            textColor=DARK_TEXT,
            leftIndent=14,
            firstLineIndent=-8,
            alignment=TA_LEFT,
            spaceAfter=4,
        ),
        "callout": ParagraphStyle(
            "CalloutText",
            parent=base["Normal"],
            fontName="Times-Roman",
            fontSize=9.4,
            leading=13.0,
            textColor=DARK_TEXT,
            alignment=TA_LEFT,
        ),
        "caption": ParagraphStyle(
            "FigureCaption",
            parent=base["Normal"],
            fontName="Times-Italic",
            fontSize=8.7,
            leading=11.8,
            textColor=SLATE,
            alignment=TA_LEFT,
            spaceBefore=4,
            spaceAfter=10,
        ),
        "table_hdr": ParagraphStyle(
            "TableHeader",
            parent=base["Normal"],
            fontName="Helvetica-Bold",
            fontSize=7.6,
            leading=9.6,
            textColor=colors.white,
            alignment=TA_LEFT,
        ),
        "table_cell": ParagraphStyle(
            "TableCell",
            parent=base["Normal"],
            fontName="Helvetica",
            fontSize=7.4,
            leading=9.5,
            textColor=DARK_TEXT,
            alignment=TA_LEFT,
        ),
        "table_cell_center": ParagraphStyle(
            "TableCellCenter",
            parent=base["Normal"],
            fontName="Helvetica",
            fontSize=7.4,
            leading=9.5,
            textColor=DARK_TEXT,
            alignment=TA_CENTER,
        ),
        "toc_sec": ParagraphStyle(
            "TocSec",
            parent=base["Normal"],
            fontName="Times-Bold",
            fontSize=8.8,
            leading=11.2,
            textColor=NAVY,
        ),
        "toc_desc": ParagraphStyle(
            "TocDesc",
            parent=base["Normal"],
            fontName="Times-Roman",
            fontSize=8.4,
            leading=11.0,
            textColor=DARK_TEXT,
        ),
        "toc_pg": ParagraphStyle(
            "TocPage",
            parent=base["Normal"],
            fontName="Times-Bold",
            fontSize=8.8,
            leading=11.2,
            textColor=NAVY,
            alignment=TA_RIGHT,
        ),
        "code": ParagraphStyle(
            "CodeBlock",
            parent=base["Code"],
            fontName="Courier",
            fontSize=7.3,
            leading=9.8,
            leftIndent=0,
            textColor=DARK_TEXT,
        ),
    }


def _make_callout(text: str, styles: dict[str, ParagraphStyle]) -> Table:
    para = Paragraph(_format_inline_md(text), styles["callout"])
    tbl = Table([[para]], colWidths=[CONTENT_WIDTH])
    tbl.setStyle(
        TableStyle(
            [
                ("BACKGROUND", (0, 0), (-1, -1), CALLOUT_BG),
                ("LINEBEFORE", (0, 0), (0, -1), 3.0, TEAL),
                ("LEFTPADDING", (0, 0), (-1, -1), 10),
                ("RIGHTPADDING", (0, 0), (-1, -1), 9),
                ("TOPPADDING", (0, 0), (-1, -1), 7),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 7),
            ]
        )
    )
    return tbl


def _make_code_box(code_text: str, styles: dict[str, ParagraphStyle]) -> Table:
    pre = Preformatted(code_text.rstrip("\n"), styles["code"])
    tbl = Table([[pre]], colWidths=[CONTENT_WIDTH])
    tbl.setStyle(
        TableStyle(
            [
                ("BACKGROUND", (0, 0), (-1, -1), CODE_BG),
                ("BOX", (0, 0), (-1, -1), 0.5, BORDER_LIGHT),
                ("LEFTPADDING", (0, 0), (-1, -1), 8),
                ("RIGHTPADDING", (0, 0), (-1, -1), 8),
                ("TOPPADDING", (0, 0), (-1, -1), 6),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 6),
            ]
        )
    )
    return tbl


def _make_md_table(rows: list[list[str]], aligns: list[str], styles: dict[str, ParagraphStyle]) -> Table:
    ncols = len(rows[0])
    # Compute minimum width so no header word or numeric token breaks mid-word
    col_weights: list[float] = []
    min_widths: list[float] = []
    for j in range(ncols):
        cells = [re.sub(r"\*\*", "", r[j]) for r in rows if j < len(r)]
        avg_len = sum(len(c) for c in cells) / max(len(cells), 1)
        max_len = max((len(c) for c in cells), default=6)
        hdr_words = re.split(r"[\s/]+", cells[0]) if cells else []
        longest_hdr_word = max((len(w) for w in hdr_words), default=4)
        # Also ensure numeric values like "2,031" or "0.800" never wrap
        short_tokens = [
            len(c) for c in cells[1:] if len(c) <= 10 and " " not in c
        ]
        longest_token = max([longest_hdr_word, *short_tokens, 5])
        min_w = min(1.05 * inch, max(0.50 * inch, (longest_token * 4.8 + 11.0)))
        min_widths.append(min_w)
        col_weights.append(max(6.0, min(42.0, 0.55 * avg_len + 0.45 * max_len)))

    # Scale minimum widths if total exceeds CONTENT_WIDTH; otherwise distribute slack by weight
    sum_min = sum(min_widths)
    if sum_min >= CONTENT_WIDTH:
        col_widths = [CONTENT_WIDTH * (w / sum_min) for w in min_widths]
    else:
        slack = CONTENT_WIDTH - sum_min
        total_w = sum(col_weights)
        col_widths = [min_widths[j] + slack * (col_weights[j] / total_w) for j in range(ncols)]

    data = []
    for r_idx, row in enumerate(rows):
        styled_row = []
        for j in range(ncols):
            txt = row[j] if j < len(row) else ""
            if r_idx == 0:
                styled_row.append(Paragraph(_format_inline_md(txt), styles["table_hdr"]))
            else:
                st = styles["table_cell_center"] if j < len(aligns) and aligns[j] == "center" else styles["table_cell"]
                styled_row.append(Paragraph(_format_inline_md(txt), st))
        data.append(styled_row)

    tbl = Table(data, colWidths=col_widths, repeatRows=1)
    style_cmds: list = [
        ("BACKGROUND", (0, 0), (-1, 0), HEADER_BG),
        ("VALIGN", (0, 0), (-1, -1), "TOP"),
        ("LINEBELOW", (0, 0), (-1, 0), 1.0, NAVY),
        ("LINEBELOW", (0, -1), (-1, -1), 0.9, NAVY),
        ("LINEBELOW", (0, 1), (-1, -2), 0.35, BORDER_LIGHT),
        ("LEFTPADDING", (0, 0), (-1, -1), 4.5),
        ("RIGHTPADDING", (0, 0), (-1, -1), 4.5),
        ("TOPPADDING", (0, 0), (-1, -1), 4.0),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 4.0),
    ]
    for r_idx in range(1, len(data)):
        if r_idx % 2 == 0:
            style_cmds.append(("BACKGROUND", (0, r_idx), (-1, r_idx), ROW_ALT))
    tbl.setStyle(TableStyle(style_cmds))
    return tbl


def _make_toc_roadmap(
    roadmap_items: list[tuple[str, str, str]],
    page_map: dict[str, int],
    styles: dict[str, ParagraphStyle],
) -> Table:
    """Render clickable Contents and Roadmap table with exact right-aligned Pass-2 page numbers."""
    header = [
        Paragraph("Section", styles["table_hdr"]),
        Paragraph("Core Question and Key Finding", styles["table_hdr"]),
        Paragraph("Page", styles["table_hdr"]),
    ]
    data = [header]
    for sec_title, summary_text, anchor in roadmap_items:
        pg = str(page_map.get(anchor, "..."))
        link_sec = f'<a href="#{anchor}" color="#1b365d"><b>{html.escape(sec_title)}</b></a>'
        link_pg = f'<a href="#{anchor}" color="#1b365d"><b>{pg}</b></a>'
        data.append(
            [
                Paragraph(link_sec, styles["toc_sec"]),
                Paragraph(_format_inline_md(summary_text), styles["toc_desc"]),
                Paragraph(link_pg, styles["toc_pg"]),
            ]
        )
    tbl = Table(data, colWidths=[1.85 * inch, 4.30 * inch, 0.55 * inch], repeatRows=1)
    cmds: list = [
        ("BACKGROUND", (0, 0), (-1, 0), HEADER_BG),
        ("VALIGN", (0, 0), (-1, -1), "TOP"),
        ("LINEBELOW", (0, 0), (-1, 0), 1.0, NAVY),
        ("LINEBELOW", (0, -1), (-1, -1), 0.9, NAVY),
        ("LINEBELOW", (0, 1), (-1, -2), 0.35, BORDER_LIGHT),
        ("LEFTPADDING", (0, 0), (-1, -1), 5),
        ("RIGHTPADDING", (0, 0), (-1, -1), 5),
        ("TOPPADDING", (0, 0), (-1, -1), 4.5),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 4.5),
    ]
    for r_idx in range(1, len(data)):
        if r_idx % 2 == 0:
            cmds.append(("BACKGROUND", (0, r_idx), (-1, r_idx), ROW_ALT))
    tbl.setStyle(TableStyle(cmds))
    return tbl


def _build_story(
    md_path: Path,
    page_map: dict[str, int],
    styles: dict[str, ParagraphStyle],
    images: dict[str, Path] | None = None,
) -> list[Flowable]:
    lines = md_path.read_text(encoding="utf-8").splitlines()
    base_dir = md_path.parent
    story: list[Flowable] = []

    # First scan H2 headings to map section prefixes -> exact anchors for clickable roadmap
    h2_anchors: dict[str, str] = {}
    for line in lines:
        if line.startswith("## "):
            title = line[3:].strip()
            anchor = _slugify(title)
            m = re.match(r"^(\d+)\.", title)
            if m:
                h2_anchors[f"Section {m.group(1)}"] = anchor
            h2_anchors[title] = anchor

    i = 0
    in_roadmap = False
    roadmap_items: list[tuple[str, str, str]] = []

    while i < len(lines):
        line = lines[i]
        stripped = line.strip()

        # Fenced code block
        if stripped.startswith("```"):
            code_lines: list[str] = []
            i += 1
            while i < len(lines) and not lines[i].strip().startswith("```"):
                code_lines.append(lines[i])
                i += 1
            story.append(Spacer(1, 3))
            story.append(_make_code_box("\n".join(code_lines), styles))
            story.append(Spacer(1, 6))
            i += 1
            continue

        # Flush roadmap block if leaving it
        if in_roadmap and stripped and not stripped.startswith("- "):
            if roadmap_items:
                story.append(_make_toc_roadmap(roadmap_items, page_map, styles))
                story.append(Spacer(1, 8))
            roadmap_items = []
            in_roadmap = False

        if stripped == "<!-- page -->":
            story.append(PageBreak())
            i += 1
            continue
        if not stripped or stripped.startswith("<!--"):
            i += 1
            continue

        if stripped == "---":
            story.append(HRFlowable(width="100%", thickness=0.8, color=BORDER_LIGHT, spaceBefore=4, spaceAfter=8))
            i += 1
            continue

        if stripped.startswith("# "):
            title_txt = stripped[2:].strip()
            story.append(Paragraph(html.escape(title_txt), styles["title"]))
            i += 1
            continue

        if stripped.startswith("**Living Technical Report"):
            story.append(Paragraph(_format_inline_md(stripped), styles["subtitle"]))
            i += 1
            continue

        if stripped.startswith("## "):
            h2_title = stripped[3:].strip()
            story.append(SectionHeading(h2_title, styles["h2"], 0))
            i += 1
            continue

        if stripped.startswith("### "):
            h3_title = stripped[4:].strip()
            if h3_title == "Contents and Roadmap":
                in_roadmap = True
                story.append(Paragraph(html.escape(h3_title), styles["h3"]))
            else:
                story.append(SectionHeading(h3_title, styles["h3"], 1))
            i += 1
            continue

        # Roadmap bullet lines -> structured clickable ToC table
        if in_roadmap and stripped.startswith("- "):
            content = stripped[2:].strip()
            # Expect: **Section N: Title** — Description
            m = re.match(r"^\*\*(.+?)\*\*\s*(?:—|-)\s*(.+)$", content)
            if m:
                sec_lbl = re.sub(r"\[([^]]+)\]\(#[^)]+\)", r"\1", m.group(1).strip())
                desc = m.group(2).strip().replace("*", "")
                sec_num_match = re.match(r"^(Section \d+)", sec_lbl)
                anchor = h2_anchors.get(sec_num_match.group(1), "") if sec_num_match else ""
                if not anchor:
                    anchor = _slugify(sec_lbl)
                roadmap_items.append((sec_lbl, desc, anchor))
            i += 1
            continue

        # Image block: ![caption](path)
        img_match = re.match(r"^!\[(.*?)\]\((.*?)\)$", stripped)
        if img_match:
            caption = img_match.group(1).strip()
            rel_img = img_match.group(2).strip()
            img_path = (base_dir / rel_img).resolve() if images is None else images.get(Path(rel_img).name)
            if img_path is None or not img_path.is_file():
                raise FileNotFoundError(f"Missing report figure {rel_img}")
            ir = ImageReader(str(img_path))
            iw, ih = ir.getSize()
            target_w = CONTENT_WIDTH
            target_h = target_w * (ih / iw)
            max_h = 5.3 * inch
            if target_h > max_h:
                target_h = max_h
                target_w = target_h * (iw / ih)
            img_flow = Image(str(img_path), width=target_w, height=target_h)
            cap_flow = Paragraph(html.escape(caption), styles["caption"])
            story.append(KeepTogether([Spacer(1, 5), img_flow, cap_flow]))
            i += 1
            continue

        # Blockquote callout
        if stripped.startswith("> "):
            q_lines = []
            while i < len(lines) and lines[i].strip().startswith("> "):
                q_lines.append(lines[i].strip()[2:].strip())
                i += 1
            story.append(Spacer(1, 3))
            story.append(_make_callout(" ".join(q_lines), styles))
            story.append(Spacer(1, 7))
            continue

        # Markdown table
        if stripped.startswith("|"):
            tbl_lines = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                tbl_lines.append(lines[i].strip())
                i += 1
            if len(tbl_lines) >= 2:
                raw_rows = [
                    [c.strip() for c in row.strip("|").split("|")]
                    for row in tbl_lines
                ]
                sep_row = raw_rows[1]
                aligns = [
                    "center" if (cell.startswith(":") and cell.endswith(":")) else "left"
                    for cell in sep_row
                ]
                data_rows = [raw_rows[0]] + raw_rows[2:]
                story.append(Spacer(1, 3))
                story.append(_make_md_table(data_rows, aligns, styles))
                story.append(Spacer(1, 8))
            continue

        # Bullet / numbered list items
        if stripped.startswith("- ") or re.match(r"^\d+\.\s+", stripped):
            if stripped.startswith("- "):
                item_txt = f"&#8226;  {_format_inline_md(stripped[2:].strip())}"
            else:
                m_num = re.match(r"^(\d+\.)\s+(.*)$", stripped)
                assert m_num is not None
                item_txt = f"<b>{m_num.group(1)}</b>  {_format_inline_md(m_num.group(2).strip())}"
            story.append(Paragraph(item_txt, styles["bullet"]))
            i += 1
            continue

        # Standard paragraph (coalesce consecutive non-special lines)
        p_lines = [stripped]
        i += 1
        while (
            i < len(lines)
            and lines[i].strip()
            and not lines[i].strip().startswith(("#", "|", "> ", "- ", "```", "![", "---"))
            and not re.match(r"^\d+\.\s+", lines[i].strip())
        ):
            p_lines.append(lines[i].strip())
            i += 1
        story.append(Paragraph(_format_inline_md(" ".join(p_lines)), styles["body"]))

    if in_roadmap and roadmap_items:
        story.append(_make_toc_roadmap(roadmap_items, page_map, styles))
        story.append(Spacer(1, 8))

    return story


def _draw_header_footer(canvas, doc) -> None:
    canvas.saveState()
    page_num = canvas.getPageNumber()
    if page_num > 1:
        canvas.setStrokeColor(BORDER_LIGHT)
        canvas.setLineWidth(0.5)
        canvas.line(0.9 * inch, letter[1] - 0.62 * inch, letter[0] - 0.9 * inch, letter[1] - 0.62 * inch)
        canvas.setFont("Times-Italic", 8.2)
        canvas.setFillColor(SLATE)
        canvas.drawString(
            0.9 * inch,
            letter[1] - 0.55 * inch,
            f"pepsynth v{__version__} — Empirical Audit of Open Peptide Synthesis Datasets",
        )
        canvas.drawRightString(letter[0] - 0.9 * inch, letter[1] - 0.55 * inch, doc.report_date)

    canvas.setFont("Times-Roman", 8.5)
    canvas.setFillColor(SLATE)
    canvas.drawCentredString(letter[0] / 2.0, 0.52 * inch, f"Page {page_num}")
    canvas.restoreState()


def compile_technical_report_pdf(md_path: Path | str, pdf_path: Path | str, *, images: dict[str, Path] | None = None) -> Path:
    """Compile Markdown technical report into a two-pass clickable PDF with exact page numbers."""
    src = Path(md_path)
    stamp = re.search(r"Living Technical Report[^\n]*?(\d{4}-\d{2}-\d{2})", src.read_text(encoding="utf-8"))
    dst = Path(pdf_path)
    dst.parent.mkdir(parents=True, exist_ok=True)
    styles = _build_styles()

    page_map: dict[str, int] = {}
    for _pass in range(2):
        doc = ReportDocTemplate(
            str(dst),
            page_map=page_map,
            report_date=stamp.group(1) if stamp else "",
            pagesize=letter,
            leftMargin=0.9 * inch,
            rightMargin=0.9 * inch,
            topMargin=0.82 * inch,
            bottomMargin=0.78 * inch,
            title=f"pepsynth v{__version__} Technical Report",
            author="OpenVax / PIRL-UNC",
        )
        story = _build_story(src, page_map, styles, images)
        previous = page_map.copy()
        doc.build(story, onFirstPage=_draw_header_footer, onLaterPages=_draw_header_footer)

        if _pass and previous != page_map:
            raise ValueError("Report pagination changed between passes")
    return dst
