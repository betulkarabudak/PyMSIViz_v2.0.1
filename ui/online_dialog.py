"""Online Compound / Lipid Identification Dialog for PyMSIViz."""

from __future__ import annotations

import csv
from PyQt5.QtCore import Qt, QThread, pyqtSignal, QUrl, QSettings
from PyQt5.QtGui import QDesktopServices
from PyQt5.QtWidgets import (
    QDialog, QVBoxLayout, QHBoxLayout, QGridLayout,
    QLabel, QLineEdit, QPushButton, QComboBox,
    QTableWidget, QTableWidgetItem, QHeaderView,
    QMessageBox, QFileDialog, QProgressBar, QGroupBox, QCheckBox,
    QStyledItemDelegate, QListView
)
from core.online_search import identify_mz_online, parse_marker_entry


class FixedHeightDelegate(QStyledItemDelegate):
    def __init__(self, h=28, parent=None):
        super().__init__(parent)
        self.h = h

    def sizeHint(self, option, index):
        sz = super().sizeHint(option, index)
        sz.setHeight(max(self.h, sz.height()))
        return sz


def fix_combo_popup(combo: QComboBox):
    combo.setStyleSheet("""
        QComboBox {
            background-color: #ffffff;
            color: #111827;
            border: 1px solid #94a3b8;
            border-radius: 4px;
            padding: 4px 8px;
            font-size: 12px;
        }
        QComboBox:hover {
            border: 1px solid #2563eb;
        }
        QComboBox::drop-down {
            subcontrol-origin: padding;
            subcontrol-position: top right;
            width: 22px;
            border-left: 1px solid #cbd5e1;
        }
    """)
    popup_css = """
        QListView {
            background-color: #ffffff;
            color: #111827;
            border: 1px solid #cbd5e1;
            outline: none;
            selection-background-color: #2563eb;
            selection-color: #ffffff;
        }
        QListView::item {
            min-height: 26px;
            padding: 5px 10px;
            color: #111827;
        }
        QListView::item:hover {
            background-color: #dbeafe;
            color: #1e40af;
        }
        QListView::item:selected,
        QListView::item:selected:active,
        QListView::item:selected:!active {
            background-color: #2563eb;
            color: #ffffff;
            font-weight: bold;
        }
    """
    v = QListView()
    v.setFocusPolicy(Qt.NoFocus)
    v.setStyleSheet(popup_css)
    v.setItemDelegate(FixedHeightDelegate(h=28, parent=v))
    v.setUniformItemSizes(True)
    combo.setView(v)


class OnlineSearchWorker(QThread):
    finished = pyqtSignal(list)
    error = pyqtSignal(str)

    def __init__(self, mz: float, tol_da: float, polarity: str, sample_context: Optional[dict] = None):
        super().__init__()
        self.mz = mz
        self.tol_da = tol_da
        self.polarity = polarity
        self.sample_context = sample_context

    def run(self):
        try:
            results = identify_mz_online(
                self.mz,
                self.tol_da,
                self.polarity,
                sample_context=self.sample_context
            )
            self.finished.emit(results)
        except Exception as e:
            self.error.emit(str(e))


class OnlineIdentificationDialog(QDialog):
    """Interactive dialog for online chemical & lipid identification."""

    def __init__(
        self,
        parent=None,
        initial_mz: float = 760.585,
        initial_tol: float = 0.05,
        sample_context: Optional[dict] = None
    ):
        super().__init__(parent)
        self.setWindowTitle("🌐 Online Metabolite & Lipid Identification (PubChem / LIPID MAPS / METASPACE)")

        # Enable full resizing, maximizing, minimizing, and independent window behavior
        self.setWindowFlags(
            Qt.Window
            | Qt.WindowTitleHint
            | Qt.WindowSystemMenuHint
            | Qt.WindowMinMaxButtonsHint
            | Qt.WindowCloseButtonHint
        )
        self.setSizeGripEnabled(True)
        self.setMinimumSize(680, 400)
        self.resize(980, 640)

        # Restore window geometry across sessions via QSettings
        self._settings = QSettings("PyMSIViz", "OnlineIdentification")
        saved_geom = self._settings.value("geometry")
        if saved_geom:
            try:
                self.restoreGeometry(saved_geom)
            except Exception:
                pass

        self.initial_mz = initial_mz
        self.selected_mz_callback = None
        self.render_mz_callback = None
        self._results = []

        if sample_context is None and parent is not None:
            parser = getattr(parent, "parser", None)
            sample_context = getattr(parser, "sample_context", None)

        if not sample_context:
            sample_context = {
                "sample_name": "Active MSI Dataset",
                "tissue_type": "Biological Sample",
                "source_origin": "imzML Dataset",
                "modality": "MALDI-TOF",
                "polarity": "Positive (+)",
                "expected_classes": "Metabolites & Lipids",
                "markers": {
                    760.585: {
                        "name": "PC(34:1)",
                        "formula": "C42H82NO8P",
                        "adduct": "[M+H]+",
                        "theor_mz": 760.5851,
                        "class": "Major Membrane Phospholipid",
                    },
                    782.567: {
                        "name": "PC(34:1)",
                        "formula": "C42H81NNaO8P",
                        "adduct": "[M+Na]+",
                        "theor_mz": 782.5670,
                        "class": "Sodium Adduct",
                    },
                    734.569: {
                        "name": "PC(32:0)",
                        "formula": "C40H80NO8P",
                        "adduct": "[M+H]+",
                        "theor_mz": 734.5694,
                        "class": "Phosphatidylcholine",
                    },
                },
            }

        self.sample_context = sample_context

        self._build_ui(initial_mz, initial_tol)

    def _build_ui(self, initial_mz: float, initial_tol: float):
        layout = QVBoxLayout(self)
        layout.setSpacing(8)

        # 0. Dataset & Tissue Context banner (extracted from loaded imzML)
        if self.sample_context:
            s_group = QGroupBox("📦 Dataset & Tissue Context (Extracted from imzML Metadata):")
            s_group.setStyleSheet(
                "QGroupBox { font-weight: bold; border: 1px solid #cbd5e1; border-radius: 6px; margin-top: 6px; padding-top: 10px; }"
                "QGroupBox::title { subcontrol-origin: margin; left: 10px; padding: 0 5px; color: #1e40af; }"
            )
            s_layout = QGridLayout(s_group)
            s_layout.setContentsMargins(10, 6, 10, 6)
            s_layout.setVerticalSpacing(4)

            s_name = self.sample_context.get("sample_name", "imzML Dataset")
            s_tissue = self.sample_context.get("tissue_type", "Biological Sample")
            s_origin = self.sample_context.get("source_origin", "Local Dataset")
            s_mod = self.sample_context.get("modality", "MALDI-TOF")
            s_pol = self.sample_context.get("polarity", "Positive (+)")
            s_exp = self.sample_context.get("expected_classes", "Metabolites & Lipids")

            lbl_s1 = QLabel(f"<b>Sample / Tissue:</b> <span style='color:#1e3a8a;'>{s_name}</span> ({s_tissue})")
            lbl_s2 = QLabel(f"<b>Instrument & Polarity:</b> {s_mod} | <b>{s_pol}</b>")
            lbl_s3 = QLabel(f"<b>Original Source Origin:</b> <code>{s_origin}</code>")
            lbl_s4 = QLabel(f"<b>Expected Analytes:</b> <span style='color:#047857;'>{s_exp}</span>")

            s_layout.addWidget(lbl_s1, 0, 0)
            s_layout.addWidget(lbl_s2, 0, 1)
            s_layout.addWidget(lbl_s3, 1, 0)
            s_layout.addWidget(lbl_s4, 1, 1)

            # If known markers exist for this tissue, provide a 1-click preset selector
            markers = self.sample_context.get("markers", {})
            if markers:
                marker_row = QHBoxLayout()
                marker_row.setSpacing(6)
                lbl_mk = QLabel("🎯 <b>Known Sample Markers:</b>")
                self.combo_markers = QComboBox()
                fix_combo_popup(self.combo_markers)
                self.combo_markers.addItem("-- Show All Validated Markers in Table --", None)
                for mk_mz, mk_raw in markers.items():
                    m_info = parse_marker_entry(mk_mz, mk_raw)
                    self.combo_markers.addItem(f"m/z {mk_mz:.2f} — {m_info['name']} {m_info['adduct']}", mk_mz)
                self.combo_markers.currentIndexChanged.connect(self._on_marker_selected)

                self.btn_render_marker = QPushButton("⚡ Render Marker Image")
                self.btn_render_marker.setStyleSheet(
                    "background: #16a34a; color: white; font-weight: bold; padding: 5px 12px; border-radius: 4px;"
                )
                self.btn_render_marker.setToolTip("Immediately display ion image for this marker in the main window")
                self.btn_render_marker.clicked.connect(self._on_render_marker_clicked)

                self.chk_auto_render = QCheckBox("⚡ Auto-render on select")
                self.chk_auto_render.setChecked(True)
                self.chk_auto_render.setStyleSheet("font-weight: bold; color: #15803d;")
                self.chk_auto_render.setToolTip("Automatically update the main window's ion image when choosing a marker")

                marker_row.addWidget(lbl_mk)
                marker_row.addWidget(self.combo_markers, 1)
                marker_row.addWidget(self.btn_render_marker)
                marker_row.addWidget(self.chk_auto_render)
                s_layout.addLayout(marker_row, 2, 0, 1, 2)

            layout.addWidget(s_group)

        # Top search parameters
        top_grid = QGridLayout()
        top_grid.setSpacing(8)

        lbl_mz = QLabel("Target m/z:")
        lbl_mz.setStyleSheet("font-weight: bold;")
        self.mz_input = QLineEdit(f"{initial_mz:.4f}")
        self.mz_input.setPlaceholderText("e.g. 760.585")

        lbl_tol = QLabel("Tolerance (±Da):")
        lbl_tol.setStyleSheet("font-weight: bold;")
        self.tol_input = QLineEdit(f"{initial_tol:.3f}")

        lbl_pol = QLabel("Polarity / Mode:")
        lbl_pol.setStyleSheet("font-weight: bold;")
        self.pol_combo = QComboBox()
        fix_combo_popup(self.pol_combo)
        self.pol_combo.addItems(["Positive (+)", "Negative (-)"])
        # Auto-preset polarity from imzML if available
        if self.sample_context.get("polarity") == "Negative (-)":
            self.pol_combo.setCurrentText("Negative (-)")
        else:
            self.pol_combo.setCurrentText("Positive (+)")

        self.btn_search = QPushButton("🔍 Search API (PubChem)")
        self.btn_search.setStyleSheet(
            "background: #2563eb; color: white; font-weight: bold; padding: 6px 14px; border-radius: 6px;"
        )
        self.btn_search.clicked.connect(self.start_search)

        self.btn_render_live = QPushButton("⚡ Render Ion Image")
        self.btn_render_live.setStyleSheet(
            "background: #16a34a; color: white; font-weight: bold; padding: 6px 14px; border-radius: 6px;"
        )
        self.btn_render_live.setToolTip("Immediately render ion image for the entered m/z and tolerance in the main window")
        self.btn_render_live.clicked.connect(self._on_render_current_clicked)

        top_grid.addWidget(lbl_mz, 0, 0)
        top_grid.addWidget(self.mz_input, 0, 1)
        top_grid.addWidget(lbl_tol, 0, 2)
        top_grid.addWidget(self.tol_input, 0, 3)
        top_grid.addWidget(lbl_pol, 0, 4)
        top_grid.addWidget(self.pol_combo, 0, 5)
        top_grid.addWidget(self.btn_search, 0, 6)
        top_grid.addWidget(self.btn_render_live, 0, 7)

        layout.addLayout(top_grid)

        # External database direct links row
        web_group = QGroupBox("Scientific MSI Repositories (1-Click Browser Query):")
        web_row = QHBoxLayout(web_group)
        web_row.setContentsMargins(8, 4, 8, 6)

        self.btn_web_lm = QPushButton("🧬 LIPID MAPS Search")
        self.btn_web_lm.setToolTip("Open LIPID MAPS Bulk Structure Search for lipids")
        self.btn_web_lm.clicked.connect(self._open_web_lipidmaps)

        self.btn_web_ms = QPushButton("🔬 METASPACE Search")
        self.btn_web_ms.setToolTip("Search METASPACE imaging annotations database")
        self.btn_web_ms.clicked.connect(self._open_web_metaspace)

        self.btn_web_pc = QPushButton("🧪 PubChem Web Search")
        self.btn_web_pc.setToolTip("Open PubChem compound search in browser")
        self.btn_web_pc.clicked.connect(self._open_web_pubchem)

        self.btn_web_up = QPushButton("🧬 UniProt Peptide Search")
        self.btn_web_up.setToolTip("For high masses (>1200 Da): Peptide / Protein search")
        self.btn_web_up.clicked.connect(self._open_web_uniprot)

        web_row.addWidget(self.btn_web_lm)
        web_row.addWidget(self.btn_web_ms)
        web_row.addWidget(self.btn_web_pc)
        web_row.addWidget(self.btn_web_up)
        layout.addWidget(web_group)

        # Progress bar
        self.prog_bar = QProgressBar()
        self.prog_bar.setRange(0, 0)
        self.prog_bar.setVisible(False)
        layout.addWidget(self.prog_bar)

        # Status text
        self.lbl_status = QLabel("Ready. Enter an m/z and click 'Search API' or select a repository above.")
        self.lbl_status.setStyleSheet("color: #4b5563; font-style: italic;")
        layout.addWidget(self.lbl_status)

        # Results table
        self.table = QTableWidget()
        self.table.setColumnCount(7)
        self.table.setHorizontalHeaderLabels([
            "Database", "Name / Identification", "Formula", "Adduct", "Theor. m/z", "Δ ppm", "Class"
        ])
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.Interactive)
        self.table.horizontalHeader().setSectionResizeMode(1, QHeaderView.Stretch)
        self.table.setSelectionBehavior(QTableWidget.SelectRows)
        self.table.setSelectionMode(QTableWidget.SingleSelection)
        self.table.setStyleSheet("QTableWidget { font-size: 11px; background: white; }")
        layout.addWidget(self.table)

        # Bottom action buttons
        bottom_row = QHBoxLayout()
        bottom_row.setSpacing(10)

        self.btn_open_browser = QPushButton("🌐 View Compound Web Page")
        self.btn_open_browser.setEnabled(False)
        self.btn_open_browser.clicked.connect(self.open_selected_in_browser)

        self.btn_apply = QPushButton("🎯 Apply & Render Image")
        self.btn_apply.setStyleSheet(
            "background: #16a34a; color: white; font-weight: bold; padding: 6px 14px; border-radius: 4px;"
        )
        self.btn_apply.setToolTip("Apply current/selected m/z and immediately render ion image in main window")
        self.btn_apply.clicked.connect(self.apply_mz_to_main)

        self.btn_export = QPushButton("💾 Export CSV (LIPID MAPS / Publication)")
        self.btn_export.setEnabled(False)
        self.btn_export.clicked.connect(self.export_csv)

        self.btn_close = QPushButton("Close")
        self.btn_close.clicked.connect(self.close)

        bottom_row.addWidget(self.btn_open_browser)
        bottom_row.addWidget(self.btn_apply)
        bottom_row.addWidget(self.btn_export)
        bottom_row.addStretch()
        bottom_row.addWidget(self.btn_close)

        layout.addLayout(bottom_row)

        self.table.itemSelectionChanged.connect(self._on_table_selection)
        self.table.doubleClicked.connect(self._on_table_double_clicked)

        # Initially display known markers directly in the database table
        self._show_dataset_markers()

    def _get_current_mz(self) -> float:
        try:
            return float(self.mz_input.text().strip())
        except Exception:
            return 760.585

    def _trigger_render(self, mz: float, tol: Optional[float] = None):
        """Invoke live rendering in the main window without closing this dialog."""
        if tol is None:
            try:
                tol = float(self.tol_input.text().strip())
            except Exception:
                tol = 0.5

        if callable(self.render_mz_callback):
            self.render_mz_callback(mz, tol)
            self.lbl_status.setText(f"⚡ Live rendered ion image for m/z {mz:.4f} (±{tol:.3f} Da) in main window")
        elif callable(self.selected_mz_callback):
            self.selected_mz_callback(mz)
            self.lbl_status.setText(f"🎯 Applied m/z {mz:.4f} to main window")

    def _on_render_current_clicked(self):
        mz = self._get_current_mz()
        try:
            tol = float(self.tol_input.text().strip())
        except Exception:
            tol = 0.5
        self._trigger_render(mz, tol)

    def _on_render_marker_clicked(self):
        if hasattr(self, "combo_markers"):
            mz_val = self.combo_markers.currentData()
            if mz_val is not None:
                self._trigger_render(float(mz_val))
                return
        mz = self._get_current_mz()
        self._trigger_render(mz)

    def _on_table_double_clicked(self, index):
        row = index.row()
        if 0 <= row < len(self._results):
            theor_mz = float(self._results[row].get("theor_mz", 0.0) or 0.0)
            if theor_mz > 0:
                self.mz_input.setText(f"{theor_mz:.4f}")
                self._trigger_render(theor_mz)

    def apply_mz_to_main(self):
        row = self.table.currentRow()
        mz_to_apply = None
        if 0 <= row < len(self._results):
            mz_to_apply = float(self._results[row].get("theor_mz", 0.0) or 0.0)
        if mz_to_apply is None or mz_to_apply <= 0:
            mz_to_apply = self._get_current_mz()

        if mz_to_apply > 0:
            self.mz_input.setText(f"{mz_to_apply:.4f}")
            self._trigger_render(mz_to_apply)

    def _open_web_lipidmaps(self):
        mz = self._get_current_mz()
        url = f"https://www.lipidmaps.org/resources/tools/bulk-structure-search?mz={mz:.4f}"
        QDesktopServices.openUrl(QUrl(url))

    def _open_web_metaspace(self):
        mz = self._get_current_mz()
        url = f"https://metaspace2020.eu/annotations?q={mz:.3f}"
        QDesktopServices.openUrl(QUrl(url))

    def _open_web_pubchem(self):
        mz = self._get_current_mz()
        url = f"https://pubchem.ncbi.nlm.nih.gov/#query={mz:.4f}"
        QDesktopServices.openUrl(QUrl(url))

    def _open_web_uniprot(self):
        url = "https://www.uniprot.org/peptidesearch"
        QDesktopServices.openUrl(QUrl(url))

    def _display_results(self, results):
        self._results = results
        self.table.setRowCount(len(results))
        if not results:
            self.btn_export.setEnabled(False)
            return

        from PyQt5.QtGui import QColor, QFont

        for r, hit in enumerate(results):
            is_target = hit.get("id") == "EXP-MATCH"

            item_db = QTableWidgetItem(str(hit.get("database", "")))
            item_name = QTableWidgetItem(str(hit.get("name", "")))
            item_form = QTableWidgetItem(str(hit.get("formula", "")))
            item_add = QTableWidgetItem(str(hit.get("adduct", "")))
            item_theor = QTableWidgetItem(f"{hit.get('theor_mz', 0.0):.4f}")
            item_ppm = QTableWidgetItem(f"{hit.get('ppm_error', 0.0):.1f}")
            item_cat = QTableWidgetItem(str(hit.get("category", "")))

            if is_target:
                bg_color = QColor("#dcfce7")  # Light green highlight
                fg_color = QColor("#14532d")  # Dark green text
                font = QFont()
                font.setBold(True)
                for it in [item_db, item_name, item_form, item_add, item_theor, item_ppm, item_cat]:
                    it.setBackground(bg_color)
                    it.setForeground(fg_color)
                    it.setFont(font)

            self.table.setItem(r, 0, item_db)
            self.table.setItem(r, 1, item_name)
            self.table.setItem(r, 2, item_form)
            self.table.setItem(r, 3, item_add)
            self.table.setItem(r, 4, item_theor)
            self.table.setItem(r, 5, item_ppm)
            self.table.setItem(r, 6, item_cat)

        self.btn_export.setEnabled(True)

    def _show_dataset_markers(self, filter_mz: Optional[float] = None):
        """Populate database table with validated sample markers from dataset metadata."""
        if not self.sample_context or not self.sample_context.get("markers"):
            return

        markers = self.sample_context["markers"]
        results = []
        sample_name = self.sample_context.get("sample_name", "imzML Dataset")
        for mk_mz, mk_raw in markers.items():
            if filter_mz is not None and abs(mk_mz - filter_mz) > 0.08:
                continue
            m_info = parse_marker_entry(mk_mz, mk_raw)
            results.append({
                "database": "imzML Context",
                "id": "EXP-MATCH",
                "name": f"🎯 {m_info['name']}",
                "formula": m_info["formula"] or self.sample_context.get("expected_classes", "Sample Marker"),
                "adduct": m_info["adduct"],
                "exact_mass": round(m_info["theor_mz"], 4),
                "theor_mz": round(m_info["theor_mz"], 4),
                "ppm_error": 0.0,
                "category": f"🎯 {m_info['class']} ({sample_name})",
                "url": ""
            })
        self._display_results(results)
        if filter_mz is None:
            self.lbl_status.setText(f"📋 Displaying {len(results)} known marker(s) from dataset context in database table.")
        else:
            self.lbl_status.setText(f"🎯 Selected known marker m/z {filter_mz:.4f} displayed in database table.")

    def _on_marker_selected(self, index: int):
        if not hasattr(self, "combo_markers"):
            return
        mz_val = self.combo_markers.currentData()
        if mz_val is None:
            self._show_dataset_markers(filter_mz=None)
            return

        theor_mz = float(mz_val)
        self.mz_input.setText(f"{theor_mz:.4f}")
        self._show_dataset_markers(filter_mz=theor_mz)
        if hasattr(self, "chk_auto_render") and self.chk_auto_render.isChecked():
            self._trigger_render(theor_mz)

    def start_search(self):
        try:
            mz = float(self.mz_input.text().strip())
            tol = float(self.tol_input.text().strip())
        except ValueError:
            QMessageBox.warning(self, "Invalid Input", "Please enter valid numeric m/z and tolerance values.")
            return

        pol = "positive" if "Positive" in self.pol_combo.currentText() else "negative"

        self.btn_search.setEnabled(False)
        self.prog_bar.setVisible(True)
        self.lbl_status.setText(f"⏳ Searching candidates for m/z {mz:.4f} (±{tol} Da)...")
        self.table.setRowCount(0)

        self.worker = OnlineSearchWorker(mz, tol, pol, sample_context=self.sample_context)
        self.worker.finished.connect(self._on_search_done)
        self.worker.error.connect(self._on_search_error)
        self.worker.start()

    def _on_search_done(self, results):
        self.prog_bar.setVisible(False)
        self.btn_search.setEnabled(True)

        if not results:
            mz = self._get_current_mz()
            if mz > 1100:
                self.lbl_status.setText(
                    f"⚠️ No small molecules found in PubChem for m/z {mz:.2f}. "
                    "For high-mass glycans / peptides (>1100 Da), use 'METASPACE' or 'UniProt' buttons above."
                )
            else:
                self.lbl_status.setText(
                    "⚠️ No matching compounds found in PubChem within given tolerance. "
                    "Try increasing tolerance or click 'LIPID MAPS' above."
                )
            self._display_results([])
            return

        has_target_match = any(hit.get("id") == "EXP-MATCH" for hit in results)
        if has_target_match:
            status_msg = f"🎯 Found direct sample match from imzML context + {len(results)-1} candidate(s)."
        else:
            status_msg = f"✅ Found {len(results)} candidate compound(s)."
        self.lbl_status.setText(status_msg)
        self._display_results(results)

    def _on_search_error(self, err_msg):
        self.prog_bar.setVisible(False)
        self.btn_search.setEnabled(True)
        self.lbl_status.setText("❌ Connection error or offline. You can use the direct 1-click database links above.")
        QMessageBox.information(
            self,
            "Online Search Information",
            f"Could not connect to online REST API:\n{err_msg}\n\n"
            "You can use the 1-click database buttons (LIPID MAPS, METASPACE, UniProt) above "
            "to query directly in your web browser."
        )

    def _on_table_selection(self):
        row = self.table.currentRow()
        has_sel = row >= 0 and row < len(self._results)
        self.btn_apply.setEnabled(True)
        url = self._results[row].get("url", "") if has_sel else ""
        self.btn_open_browser.setEnabled(bool(url))

    def open_selected_in_browser(self):
        row = self.table.currentRow()
        if 0 <= row < len(self._results):
            url = self._results[row].get("url", "")
            if url:
                QDesktopServices.openUrl(QUrl(url))

    def export_csv(self):
        if not self._results:
            return
        path, _ = QFileDialog.getSaveFileName(
            self,
            "Export Candidates CSV",
            "online_identification_candidates.csv",
            "CSV Files (*.csv)"
        )
        if not path:
            return

        try:
            with open(path, "w", newline="", encoding="utf-8") as f:
                writer = csv.writer(f)
                writer.writerow([
                    "Database", "ID", "Name", "Formula", "Adduct", "Theoretical_mz", "PPM_Error", "Category", "URL"
                ])
                for hit in self._results:
                    writer.writerow([
                        hit.get("database", ""),
                        hit.get("id", ""),
                        hit.get("name", ""),
                        hit.get("formula", ""),
                        hit.get("adduct", ""),
                        hit.get("theor_mz", ""),
                        hit.get("ppm_error", ""),
                        hit.get("category", ""),
                        hit.get("url", ""),
                    ])
            QMessageBox.information(self, "Export Success", f"Exported {len(self._results)} candidates to:\n{path}")
        except Exception as e:
            QMessageBox.critical(self, "Export Failed", str(e))

    def closeEvent(self, event):
        """Preserve dialog geometry on close so user's preferred size and position persist across sessions."""
        try:
            if hasattr(self, "_settings") and self._settings is not None:
                self._settings.setValue("geometry", self.saveGeometry())
        except Exception:
            pass
        if self.parent() is not None and hasattr(self.parent(), "_online_dialog_geometry"):
            self.parent()._online_dialog_geometry = self.saveGeometry()
        super().closeEvent(event)

