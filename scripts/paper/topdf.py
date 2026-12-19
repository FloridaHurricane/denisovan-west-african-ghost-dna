import sys
from playwright.sync_api import sync_playwright
html, pdf, footer = sys.argv[1], sys.argv[2], sys.argv[3]
with sync_playwright() as p:
    b = p.chromium.launch(executable_path='/usr/bin/google-chrome')
    pg = b.new_page()
    import os; pg.goto('file://' + os.path.abspath(html), wait_until='networkidle')
    pg.pdf(path=pdf, format='Letter', print_background=True, display_header_footer=True,
           header_template='<span></span>',
           footer_template=f'<div style="font-size:6.5pt;font-family:Liberation Sans,sans-serif;color:#666;width:100%;text-align:center;">{footer} | Page <span class="pageNumber"></span> of <span class="totalPages"></span></div>',
           margin={'top':'0.42in','bottom':'0.5in','left':'0.44in','right':'0.44in'})
    b.close()
