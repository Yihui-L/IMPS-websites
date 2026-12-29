// Optional, macOS: swift Source-Code/tools/check_webkit.swift 1440
// Runs only against this manual's generated pages. No remote request is needed.
import AppKit
import WebKit

func fail(_ message: String) -> Never {
    fputs(message + "\n", stderr)
    exit(1)
}

@MainActor final class ManualCheck: NSObject, WKNavigationDelegate {
    let site = URL(fileURLWithPath: #filePath).deletingLastPathComponent()
        .deletingLastPathComponent().deletingLastPathComponent()
    var pages = ["index.html", "Source-Code/index.html", "Source-Code/ipo.html",
                 "Source-Code/coupling.html", "Source-Code/optimization.html",
                 "Source-Code/vmec.html", "Source-Code/desc.html", "Source-Code/t3d.html",
                 "Source-Code/sfincs.html", "Source-Code/io.html", "Source-Code/workflow.html"]
    var phase = "pages"

    func next(_ web: WKWebView) {
        let file = site.appendingPathComponent(pages.removeFirst())
        web.loadFileURL(file, allowingReadAccessTo: site)
    }
    func webView(_ web: WKWebView, didFail navigation: WKNavigation!, withError error: Error) {
        fail("Navigation failed: \(error)")
    }
    func webView(_ web: WKWebView, didFinish navigation: WKNavigation!) {
        DispatchQueue.main.asyncAfter(deadline: .now() + 0.18) {
            self.check(web)
        }
    }

    func check(_ web: WKWebView) {
        let test = """
        (() => {
          const q = s => document.querySelector(s), all = s => [...document.querySelectorAll(s)];
          let result = [];
          if(document.documentElement.scrollWidth > innerWidth + 1) result.push('page overflow');
          if(!q('.side-toc h2') || !all('.side-toc li a').some(a=>a.innerText==='IMPS框架流程图'))
              result.push('navigation');
          if(all('.side-toc a, .document math, .loops a').some(a=>a.getBoundingClientRect().height<1))
              result.push('missing elements');
          if(q('.loops')) {
            const stages=all('.stage').map(a=>a.getBoundingClientRect());
            const wide=q('.loops').clientWidth>752;
            if (stages.length!==3 || (wide ? stages[1].left<=stages[0].left : stages[1].top<=stages[0].top))
                result.push('diagram layout');
          }
          if ('\(phase)'==='search' && !q('#results a[href="io.html#handoff"]')) result.push('search match');
          if ('\(phase)'==='hit' && (location.hash!=='#handoff' || !q('#handoff'))) result.push('anchor');
          return result;
        })()
        """
        web.evaluateJavaScript(test) { value, error in
            if let error { fail("Validation failed: \(error)") }
            guard let issues = value as? [String], issues.isEmpty else {
                fail("\(web.url?.lastPathComponent ?? "?"): \(String(describing: value))")
            }
            if !self.pages.isEmpty { self.next(web); return }
            let command: String
            switch self.phase {
            case "pages":
                self.phase = "search"
                command = "document.querySelector('.side-search input').value='handoff';document.querySelector('.side-search').submit()"
            case "search":
                self.phase = "hit"
                command = "document.querySelector('#results a[href=\"io.html#handoff\"]').click()"
            default:
                print("Verified \(Int(web.frame.width)) px: 12 pages, diagram, navigation, search and result link.")
                exit(0)
            }
            web.evaluateJavaScript(command) { _, err in if let err { fail("Action failed: \(err)") } }
        }
    }
}

guard CommandLine.arguments.count == 2, let width = Int(CommandLine.arguments[1]), width >= 320 else {
    fail("Usage: swift Source-Code/tools/check_webkit.swift WIDTH")
}
let app = NSApplication.shared
app.setActivationPolicy(.accessory)
let frame = NSRect(x: 0, y: 0, width: width, height: 950)
let window = NSWindow(contentRect: frame, styleMask: [.borderless], backing: .buffered, defer: false)
let config = WKWebViewConfiguration()
config.websiteDataStore = .nonPersistent()
let web = WKWebView(frame: frame, configuration: config)
window.contentView = web
window.orderBack(nil)
MainActor.assumeIsolated {
    let checker = ManualCheck()
    web.navigationDelegate = checker
    checker.next(web)
    DispatchQueue.main.asyncAfter(deadline: .now() + 25) { fail("Timeout verifying handbook") }
    withExtendedLifetime((window, checker)) { app.run() }
}
